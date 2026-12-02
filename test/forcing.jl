using VortexPasta
using VortexPasta.Filaments
using VortexPasta.BiotSavart
using VortexPasta.PredefinedCurves
using VortexPasta.Forcing
using VortexPasta.FilamentIO
using VortexPasta.SyntheticFields
using VortexPasta.Timestepping
using VortexPasta.Diagnostics
using KernelAbstractions: KernelAbstractions as KA, POCLBackend
using JLArrays
using LinearAlgebra: ×, norm
using UnicodePlots
using Rotations
using Random
using StableRNGs
using Test

# KernelAbstractions backends to test GPU implementations on the CPU.
if VERSION < v"1.12"
    # JLBackend fails on Julia 1.11 (error in KA kernel compilation).
    const BACKENDS_GPU = (POCLBackend(),)
else
    const BACKENDS_GPU = (POCLBackend(), JLBackend())
end

include("jlarray_compat.jl")  # to make things work with JLArrays

function generate_biot_savart_parameters(::Type{T}; aspect, L = 2π, rcut = L / 3, kws...) where {T}
    Γ = 2.0
    a = 1e-6
    Δ = 1/4
    Ls = aspect .* L
    splitting = KaiserBesselSplitting(; Ls, rtol = 1e-6, rcut)
    ParamsBiotSavart(
        T;
        Γ, a, Δ, splitting,
        backend_short = CellListsBackend(),
        backend_long = NonuniformFFTsBackend(σ = T(1.5), m = HalfSupport(4)),
        quadrature = GaussLegendre(3),
        kws...,
    )
end

function generate_point_vortices(rng, N, Ls::NTuple{2, T}; neutral = false) where {T <: AbstractFloat}
    if neutral && isodd(N)
        error("number of vortices must be even for neutral charge")
    end
    points = Vector{Vec2{T}}(undef, N)
    signs = similar(points, SignValue)
    for j in eachindex(points)
        points[j] = rand(rng, Vec2{T}) .* Ls  # rescale positions
        signs[j] = rand(rng, Bool) ? UP : DOWN  # randomly choose UP or DOWN
    end
    if neutral
        signs[begin:(end ÷ 2)] .= UP
        signs[(end ÷ 2 + 1):end] .= DOWN
    end
    PointVortexState(points, signs)
end

function check_fourier_forcing_bs(iter)
    (; cache_bs, prob, forcing, forcing_cache) = iter
    (; Γ, Ls) = prob.p

    @assert forcing isa FourierBandForcingBS

    (; longrange) = cache_bs
    (; field, wavenumbers, state) = BiotSavart.get_longrange_field_fourier(longrange)
    k²_min = forcing.kmin^2
    k²_max = forcing.kmax^2
    callback(û, idx) = let
        k⃗ = @inbounds getindex.(wavenumbers, idx)
        k² = sum(abs2, k⃗)
        ifelse(k²_min <= k² < k²_max, û, map(zero, û))
    end
    vs_filt = similar(longrange.outputs.velocity)
    BiotSavart.interpolate_to_physical!(callback, vs_filt, longrange)

    _check_fourier_forcing_bs(iter, vs_filt)  # note: 3D test is not implemented yet

    nothing
end

# 2D case
function _check_fourier_forcing_bs(iter::PointVortexSolver, vs_filt)
    (; forcing) = iter
    (; Γ, Ls) = iter.prob.p
    (; signs) = Timestepping.get_vortices(iter)
    ẑ = BiotSavart.ZetaHat()
    vf_expected = similar(vs_filt)
    if iszero(forcing.ε_target)
        for i in eachindex(signs, vs_filt, vf_expected)
            vf_expected[i] = forcing.α * signs[i] * (ẑ × vs_filt[i])
        end
    else
        ε_base = 0.0
        for i in eachindex(vs_filt)
            ε_base += sum(abs2, vs_filt[i])
        end
        ε_base *= Γ / prod(Ls)
        α = forcing.ε_target / ε_base
        for i in eachindex(signs, vf_expected, vs_filt)
            vf_expected[i] = α * signs[i] * (ẑ × vs_filt[i])
        end
    end
    # @show norm(iter.vf - vf_expected) / norm(vf_expected)
    @test vf_expected ≈ iter.vf rtol=1e-6
    nothing
end

function filaments_from_functions(funcs::NTuple{N, F}, args...) where {N, F <: Function}
    isempty(funcs) && return ()
    S = first(funcs)
    f = Filaments.init(S, args...)
    f_next = filaments_from_functions(Base.tail(funcs), args...)
    (f, f_next...)
end

function generate_filaments(N; Ls, small_scales = false)
    r(t) = if small_scales
        0.1 * cispi(2t) + 0.2 * cispi(N/4 * t)
    else
        0.1 * cispi(2t)
    end
    p = PeriodicLine(; r)  # perturbed straight line
    T = Float64
    method = QuinticSplineMethod()
    funcs = (
        define_curve(p; scale = Ls, translate = (1 / 4, 1 / 4, 1 / 2) .* Ls, orientation = +1),
        define_curve(p; scale = Ls, translate = (3 / 4, 1 / 4, 1 / 2) .* Ls, orientation = -1),
        define_curve(p; scale = Ls, translate = (1 / 4, 3 / 4, 1 / 2) .* Ls, orientation = -1),
        define_curve(p; scale = Ls, translate = (3 / 4, 3 / 4, 1 / 2) .* Ls, orientation = +1),
    )
    collect(filaments_from_functions(funcs, ClosedFilament{T}, N, method))
end

function generate_random_rings(Np, nrings; R, Ls)
    rng = StableRNG(42)
    map(1:nrings) do _
        T = eltype(Ls)
        translate = Ls .* rand(rng, Vec3{T})
        rotate = rand(rng, Rotations.QuatRotation)
        S = define_curve(Ring(); scale = R, translate, rotate)
        method = QuinticSplineMethod()
        Filaments.init(S, ClosedFilament{T}, Np, method)
    end
end

function simulate(
        prob::VortexFilamentProblem, forcing, dissipation = NoDissipation();
        dt_factor = 1.0, callback = Returns(nothing), affect_t! = Returns(nothing),
    )
    δ = minimum(node_distance, prob.fs)
    dt = BiotSavart.kelvin_wave_period(prob.p, δ) * dt_factor
    reconnect = ReconnectBasedOnDistance(δ / 2)
    refinement = RefineBasedOnSegmentLength(0.8 * δ)
    adaptivity = AdaptBasedOnSegmentLength(dt_factor) | AdaptBasedOnVelocity(δ / 2)
    iter = @inferred init(
        prob, RK4();
        forcing, dissipation, affect_t!, callback,
        dt, reconnect, refinement, adaptivity,
    )
    if affect_t! !== Returns(nothing)
        @test match(r"affect_t\!: Function", repr(iter)) !== nothing  # check that affect_t! appears in println(iter)
    end
    if dissipation isa SmallScaleDissipationBS
        @test match(r"dissipation: SmallScaleDissipationBS", repr(iter)) !== nothing  # check that dissipation parameters are printed
    end
    if forcing isa FourierBandForcing
        @test iter.vs !== iter.vL
    elseif forcing isa FourierBandForcingBS && dissipation isa NoDissipation
        @test iter.vs !== iter.vL
        # Check that vf is separately stored and that it contains the right thing.
        @test iter.vL ≈ iter.vs + iter.vf rtol=1e-16
        # @test iter.vL == iter.vs + iter.vf
    end
    quad = GaussLegendre(3)
    E_init = Diagnostics.kinetic_energy(iter; quad)
    L_init = Diagnostics.filament_length(iter; quad)
    E_final = E_init
    L_final = L_init
    ks_spec, Ek_init = Diagnostics.energy_spectrum(iter)
    _, Hk_init = Diagnostics.helicity_spectrum(iter)
    while iter.t < prob.tspan[2]
        E = Diagnostics.kinetic_energy(iter; quad)
        E_final = E
        L = Diagnostics.filament_length(iter; quad)
        L_final = L
        Nf = length(iter.fs)
        Np = sum(length, iter.fs; init = 0)
        # @show iter.t, E, L, Nf, Np
        step!(iter)
    end
    _, Ek_final = Diagnostics.energy_spectrum(iter)
    _, Hk_final = Diagnostics.helicity_spectrum(iter)
    E_ratio = E_final / E_init
    L_ratio = L_final / L_init
    spectra = (; ks = ks_spec, Ek_init, Ek_final, Hk_init, Hk_final,)
    (; iter, E_ratio, L_ratio, spectra,)
end

# Check that the Fourier band forcing computes the right thing.
function check_fourier_band_forcing(forcing::FourierBandForcing, f::AbstractFilament, vL_computed, vs_self, cache_bs::BiotSavart.BiotSavartCache)
    vn_band = (forcing.vn)::FourierBandVectorField
    vs_band = (@inferred similar(vn_band))::FourierBandVectorField
    @test length(vs_band) == length(vn_band)  # same number of Fourier coefficients
    @test vs_band.qs == vn_band.qs    # same wavevectors
    @test vs_band.Δks == vn_band.Δks  # same wavevectors

    # Copy coefficients from vs_hat
    data_bs = @inferred BiotSavart.get_longrange_field_fourier(cache_bs)
    @test data_bs.state.quantity == :velocity
    @test data_bs.state.smoothing_scale == 0  # the field has not been smoothed
    vs_hat = map(Array, data_bs.field)  # GPU -> CPU copy in case `field` is a tuple of GPU arrays
    ks_grid = data_bs.wavenumbers
    SyntheticFields.from_fourier_grid!(vs_band, vs_hat, ks_grid)  # copy coefficients of smoothed velocity field

    # Compute v_{ns} in Fourier band
    vns_band = similar(vn_band)
    @. vns_band.cs = vn_band.cs - vs_band.cs

    # Estimate vL
    vL = similar(vL_computed)
    for i in eachindex(vL, f)
        s⃗ = f[i]
        s⃗′ = f[i, UnitTangent()]
        v⃗ₙₛ = vns_band(s⃗)
        vL[i] = vs_self[i] + forcing.α * s⃗′ × v⃗ₙₛ - forcing.α′ * s⃗′ × (s⃗′ × v⃗ₙₛ)
    end

    let a = collect(vL), b = collect(vL_computed)   # the `collect` is just in case these are PaddedVectors
        @test a ≈ b
    end

    nothing
end

function filaments_to_vtkhdf(filename, iter)
    save_checkpoint(filename, iter; refinement = 4) do io
        io["velocity_self"] = iter.vs
        io["velocity_total"] = iter.vL
    end
end

function plot_spectra(spectra; title)
    (; ks, Ek_init, Ek_final,) = spectra
    plt = @views lineplot(ks[2:end], Ek_init[2:end]; title, xscale = :log10, yscale = :log10, ylim = (1e-4, 1e-1), name = "Initial")
    @views lineplot!(plt, ks[2:end], Ek_final[2:end]; name = "Final")
    display(plt)
end

function get_energy_at_normalised_wavevector(cache::BiotSavart.BiotSavartCache, q⃗::NTuple{N}) where {N}
    Ls = cache.params.Ls
    Δks = @. 2 * (π / Ls)
    k⃗ = q⃗ .* Δks  # unnormalised wavevector
    # k² = sum(abs2, k⃗)

    (; field, wavenumbers, state,) = BiotSavart.get_longrange_field_fourier(cache)

    # Find wavevector
    wavenumbers::NTuple{N, AbstractVector}
    inds_pos = map(wavenumbers, k⃗) do ks, k
        findfirst(==(k), ks)
    end
    @assert all(!isnothing, inds_pos)

    # Unsmoothed velocity at wavevector k⃗
    @assert state.quantity == :velocity
    @assert state.smoothing_scale == 0
    v̂ = Vec3(map(u -> u[inds_pos...], field))

    # Energy at wavevectors k⃗ and -k⃗ (assuming Hermitian symmetry) -> hence no division by 2!
    Ek = sum(abs2, v̂)

    Ek
end

@testset "Forcing and dissipation (3D)" begin
    save_files = false
    plots = false

    # Compute self-induced velocity of vortex filaments
    N = 32
    aspect = (1, 1, 2)
    params = generate_biot_savart_parameters(Float64; aspect, rcut = 2π / 4)
    # fs = generate_filaments(N; Ls = params.Ls, small_scales = true)
    nrings = 16
    fs = generate_random_rings(N, nrings; R = 0.8 * π, Ls = params.Ls)
    cache_bs = BiotSavart.init_cache(params)
    vs = map(similar ∘ nodes, fs)
    velocity_on_nodes!(vs, cache_bs, fs)
    vs_self = map(copy, vs)

    # ks, Ek = Diagnostics.energy_spectrum(cache_bs)
    # lineplot(ks[2:end], Ek[2:end]; xscale = log10, yscale = log10)

    # Obtain velocity field in Fourier space
    data = BiotSavart.get_longrange_field_fourier(cache_bs)
    vs_hat = data.field
    state = data.state
    @test state.quantity == :velocity
    @test state.smoothing_scale == 0

    # Initialise random normal fluid velocity in Fourier space
    rng = StableRNG(42)
    Ls = params.Ls

    @testset "Static" begin
        vn = @inferred FourierBandVectorField(undef, Ls; kmin = 0.1, kmax = 10.5)
        vn_rms = 1.0
        SyntheticFields.init_coefficients!(rng, vn, vn_rms)  # randomly set non-zero Fourier coefficients of the velocity field
        @testset "NormalFluidForcing" begin
            forcing = @inferred NormalFluidForcing(vn; α = 0.8, α′ = 0.2)
            cache = @inferred Forcing.init_cache(forcing, cache_bs)
            Forcing.update_cache!(cache, forcing, cache_bs)  # doesn't do anything for NormalFluidForcing
            @test startswith("NormalFluidForcing")(repr(forcing))
            for i in eachindex(fs, vs)
                copyto!(vs[i], vs_self[i])  # self-induced velocity (before forcing)
                Forcing.apply!(forcing, cache, vs[i], fs[i])
            end
        end
        @testset "FourierBandForcing" begin
            forcing = @inferred FourierBandForcing(vn; α = 0.8, α′ = 0.2)
            cache = @inferred Forcing.init_cache(forcing, cache_bs)
            Forcing.update_cache!(cache, forcing, cache_bs)
            @test startswith("FourierBandForcing")(repr(forcing))
            for i in eachindex(fs, vs)
                copyto!(vs[i], vs_self[i])  # self-induced velocity (before forcing)
                Forcing.apply!(forcing, cache, vs[i], fs[i])
                check_fourier_band_forcing(forcing, fs[i], vs[i], vs_self[i], cache_bs)
            end
        end
        @testset "FourierBandForcingBS" begin
            ε_target = 3.0
            forcing = @inferred FourierBandForcingBS(; kmin = 0.01, kmax = 3.99, ε_target, modify_length = false)
            prob = VortexFilamentProblem(fs, 0.1, params)
            iter = init(prob, RK4(); dt = 1e-3, forcing)
            ε_actual = Diagnostics.energy_injection_rate(iter, iter.vf)
            ks_flux, fluxes = Diagnostics.energy_flux(iter, 1.0:1.0:8.0)
            # @show (ε_actual - ε_target) / ε_target
            # @show (fluxes.vf[4] - ε_target) / ε_target
            @test ε_actual ≈ ε_target rtol=0.02
            @test fluxes.vf[4] ≈ ε_target rtol=0.002  # this estimate excludes energy injected at smaller scales
            if plots
                let plt = lineplot(ks_flux, fluxes.vf)
                    hline!(plt, ε_target)
                    display(plt)
                end
            end
        end
    end

    # We perform a short simulation and simply check that energy augmented.
    @testset "Simulation" begin
        vn_rms = 0.5
        α = 5.0
        α′ = 0.0
        vn = @inferred FourierBandVectorField(undef, Ls; kmin = 0.1, kmax = 1.5)
        Random.seed!(rng, 42)
        SyntheticFields.init_coefficients!(rng, vn, vn_rms)  # randomly set non-zero Fourier coefficients of the velocity field
        tmax = 0.2
        prob = VortexFilamentProblem(fs, (zero(tmax), tmax), params)
        @testset "NormalFluidForcing" begin
            forcing = @inferred NormalFluidForcing(vn; α, α′)
            (; iter, E_ratio, spectra) = simulate(prob, forcing)
            # @show E_ratio  # = 0.29852087401065563  // energy is dissipated in this case
            @test 0.25 < E_ratio < 0.35
            save_files && filaments_to_vtkhdf("forcing_normal.vtkhdf", iter)
            plots && plot_spectra(spectra; title = "NormalFluidForcing")
        end
        @testset "NormalFluidForcing (time varying)" begin
            forcing = @inferred NormalFluidForcing(vn; α, α′)
            cs₀ = copy(vn.cs)  # initial Fourier coefficients of the forcing
            function affect_t!(iter, t)
                # Modify forcing with a chosen frequency
                ω = 1 * 2π / tmax
                @. iter.forcing.vn.cs = cs₀ * cis(ω * t)  # multiply initial coefficients by exp(im * ω * t)
            end
            (; iter, E_ratio, spectra) = simulate(prob, forcing; affect_t!)
            # @show E_ratio  # = 0.23904038368827613
            @test 0.20 < E_ratio < 0.30
        end
        @testset "FourierBandForcing" begin
            forcing = @inferred FourierBandForcing(vn; α, α′)
            (; iter, E_ratio, spectra) = simulate(prob, forcing)
            @test 1.02 < E_ratio < 1.06
            save_files && filaments_to_vtkhdf("forcing_band.vtkhdf", iter)
            plots && plot_spectra(spectra; title = "FourierBandForcing")
        end
        @testset "FourierBandForcing (filtered vorticity)" begin
            forcing = @inferred FourierBandForcing(vn; α, α′, filtered_vorticity = true)
            (; iter, E_ratio, spectra) = simulate(prob, forcing)
            @test 0.86 < E_ratio < 0.94
            save_files && filaments_to_vtkhdf("forcing_band_filtered_vorticity.vtkhdf", iter)
            plots && plot_spectra(spectra; title = "FourierBandForcing (filtered vorticity)")
        end
        @testset "FourierBandForcingBS (constant α)" begin
            forcing = @inferred FourierBandForcingBS(; α = 2.5, kmin = 0.5, kmax = 2.5)
            (; iter, E_ratio, spectra) = simulate(prob, forcing)
            @test 1.14 < E_ratio < 1.18
        end
        @testset "FourierBandForcingBS (constant ε_target, modify_length = true)" begin
            forcing = @inferred FourierBandForcingBS(; ε_target = 0.05, kmin = 0.5, kmax = 2.5, modify_length = true)
            (; iter, E_ratio, L_ratio, spectra) = simulate(prob, forcing)
            @test 0.94 < L_ratio < 0.96
            @test 0.94 < E_ratio < 0.96
        end
        @testset "FourierBandForcingBS (constant ε_target, modify_length = false)" begin
            forcing = @inferred FourierBandForcingBS(; ε_target = 0.05, kmin = 0.5, kmax = 2.5, modify_length = false)
            (; iter, E_ratio, L_ratio, spectra) = simulate(prob, forcing)
            @test 0.94 < L_ratio < 0.96
            @test 0.95 < E_ratio < 0.97
        end
        @testset "FourierBandForcingBS (constant α and α′)" begin
            forcing = @inferred FourierBandForcingBS(; α = 2.5, α′ = 1.0, kmin = 0.5, kmax = 2.5)
            (; iter, E_ratio, spectra) = simulate(prob, forcing)
            @test 1.13 < E_ratio < 1.20
        end
        @testset "FourierBandForcingBS (constant ε_target, α′ = $α′)" for α′ in (0.0, 1.0)
            forcing = @inferred FourierBandForcingBS(; ε_target = 0.05, α′, kmin = 1.5, kmax = 2.5)
            times = Float64[]
            energy_k = Float64[]  # energy at forced wavevectors
            energy = Float64[]
            ε_inj_time = Float64[]  # we currently don't use this
            function callback(iter)
                iter.nstep == 0 && empty!.((times, energy, energy_k))
                Ek = sum(iter.forcing_cache.qs) do q⃗  # sum energies of all forced wavevectors
                    get_energy_at_normalised_wavevector(iter.cache_bs, q⃗)
                end
                E = Diagnostics.kinetic_energy(iter; quad = GaussLegendre(3))
                ε = Diagnostics.energy_injection_rate(iter; quad = GaussLegendre(3))
                push!(times, iter.t)
                push!(energy_k, Ek)
                push!(energy, E)
                push!(ε_inj_time, ε)
                nothing
            end
            (; iter, E_ratio, spectra) = simulate(prob, forcing; callback, dt_factor = 0.5)
            # @show α′, E_ratio
            @test 0.95 < E_ratio < 0.98
            let
                quad = GaussLegendre(3)
                ks_flux, fluxes = @inferred Diagnostics.energy_flux(iter, 8; quad)
                @test length(ks_flux) ≤ 8
                @test length(fluxes) == 3
                @test hasproperty(fluxes, :vs)
                @test hasproperty(fluxes, :vinf)
                @test hasproperty(fluxes, :vf)
                @test fluxes.vf[end] > 0  # positive energy injection
                # Compute energy transfer matrix and check that it's consistent with energy fluxes.
                ks_transfer, Tmat = @inferred Diagnostics.energy_transfer_matrix(iter, 8; quad)
                @test norm(Tmat + Tmat') < eps(eltype(Tmat))  # matrix is antisymmetric
                @test ks_flux == ks_transfer  # this is the default
                T_k = vec(sum(Tmat; dims = 1))
                @test length(T_k) == length(ks_transfer) + 1
                fluxes_from_Tmat = cumsum(T_k)
                @test fluxes_from_Tmat[begin:(end - 1)] ≈ fluxes.vs
                @test abs(fluxes_from_Tmat[end]) < eps(eltype(fluxes_from_Tmat))  # the last element is zero
            end
        end
        @testset "FourierBandForcingBS (single k⃗)" begin
            qs = [(1, 2, 3)]  # force a single wavevector
            forcing = @inferred FourierBandForcingBS(; ε_target = 0.01, qs)
            # @test repr(forcing)
            times = Float64[]
            energy_k = Float64[]
            energy = Float64[]
            ε_inj_time = Float64[]  # we currently don't use this
            function callback(iter)
                iter.nstep == 0 && empty!.((times, energy, energy_k, ε_inj_time))
                Ek = get_energy_at_normalised_wavevector(iter.cache_bs, qs[1])
                E = Diagnostics.kinetic_energy(iter; quad = GaussLegendre(3))
                ε = Diagnostics.energy_injection_rate(iter; quad = GaussLegendre(3))
                push!(times, iter.t)
                push!(energy_k, Ek)
                push!(energy, E)
                push!(ε_inj_time, ε)
                nothing
            end
            (; iter, E_ratio, spectra) = simulate(prob, forcing; callback)
            # In the following plot, one sees that energy at the active wavevector
            # linearly increases with the wanted ε_target at the beginning. Later it
            # saturates and tends to decrease, perhaps due to energy transfers to other
            # wavevectors.
            a, b = 0.01, 0.1  # temporal limits of linear energy growth (roughly)
            plots && let plt = lineplot(times, energy_k; xlim = (0, 1))
                lineplot!(plt, times, times * forcing.ε_target)
                vline!(plt, a)
                vline!(plt, b)
                display(plt)
            end
            save_files && open("energy_k.dat", "w") do io
                for i in eachindex(times, energy_k)
                    println(io, times[i], '\t', energy_k[i])
                end
            end
            # Check linear evolution at beginning of simulation, with the expected ε.
            let a = searchsortedlast(times, a), b = searchsortedlast(times, b)
                local ε_inj = (energy_k[b] - energy_k[a]) / (times[b] - times[a])  # energy injection rate at wavenumber k⃗
                # @show (ε_inj - forcing.ε_target) / forcing.ε_target
                @test ε_inj ≈ forcing.ε_target rtol=0.4  # the agreement is not that great, but that's ok
            end
        end
    end

    @testset "Dissipation" begin
        tmax = 1.0
        # fs_diss = generate_filaments(N; Ls, small_scales = true)
        fs_diss = generate_random_rings(N, nrings; R = 0.8 * π, Ls = params.Ls)
        prob_diss = VortexFilamentProblem(fs_diss, (zero(tmax), tmax), params)
        kdiss = 3  # dissipate at relatively small k for testing purposes

        times = Float64[]
        energy = Float64[]
        ε_inj_time = Float64[]
        ε_diss_time = Float64[]

        function callback(iter)
            iter.nstep == 0 && empty!.((times, energy, ε_inj_time, ε_diss_time))
            E = Diagnostics.kinetic_energy(iter; quad = GaussLegendre(3))
            if iter.forcing isa FourierBandForcingBS
                ε_inj = Diagnostics.energy_injection_rate(iter, iter.vf; quad = GaussLegendre(3))
            else
                ε_inj = 0.0  # iter.vf is not defined
            end
            ε_diss = -Diagnostics.energy_injection_rate(iter, iter.vdiss; quad = GaussLegendre(3))
            push!(times, iter.t)
            push!(energy, E)
            push!(ε_inj_time, ε_inj)
            push!(ε_diss_time, ε_diss)
            nothing
        end

        @testset "DissipationBS: Constant α" begin
            dissipation = @inferred DissipationBS(; α = 0.1)
            (; iter, E_ratio, spectra) = simulate(prob_diss, NoForcing(), dissipation; callback)
            @test iter.vL ≈ iter.vs + iter.vdiss
            @test all(>(0), ε_diss_time)  # energy dissipation is positive
            @test all(<(0), diff(energy) ./ diff(times))  # energy is actually lost
            plots && plot_spectra(spectra; title = "DissipationBS (constant α)")
        end

        @testset "DissipationBS: Constant ε_target" begin
            dissipation = @inferred DissipationBS(; ε_target = 1e-2)
            (; iter, E_ratio, spectra) = simulate(prob_diss, NoForcing(), dissipation; callback)
            @test iter.vL ≈ iter.vs + iter.vdiss
            # @test all(>(0), ε_diss_time)  # energy dissipation is positive
            # display(lineplot(times, energy))
            # @show energy[end] / energy[begin]
            @test energy[end] < 0.9 * energy[begin]  # energy is actually lost
            # Chosen dissipation rate is close to the actual dissipation rate.
            ε_diss_mean = sum(ε_diss_time) / length(ε_diss_time)
            @test ε_diss_mean ≈ dissipation.ε_target rtol=0.15
            plots && plot_spectra(spectra; title = "DissipationBS (constant ε_target)")
            let
                ks, fluxes = @inferred Diagnostics.energy_flux(iter, 8; quad = GaussLegendre(3))
                @test length(ks) ≤ 8
                @test length(fluxes) == 3
                @test hasproperty(fluxes, :vs)
                @test hasproperty(fluxes, :vinf)
                @test hasproperty(fluxes, :vdiss)
            end
        end

        @testset "SmallScaleDissipationBS: Constant α" begin
            dissipation = @inferred SmallScaleDissipationBS(; α = 0.1, kdiss)
            (; iter, E_ratio, spectra) = simulate(prob_diss, NoForcing(), dissipation; callback)
            @test iter.vL ≈ iter.vs + iter.vdiss
            @test all(>(0), ε_diss_time)  # energy dissipation is positive
            @test all(<(0), diff(energy) ./ diff(times))  # energy is actually lost
            plots && plot_spectra(spectra; title = "SmallScaleDissipationBS (constant α)")
        end

        @testset "SmallScaleDissipationBS: Constant ε_target" begin
            dissipation = @inferred SmallScaleDissipationBS(; ε_target = 1e-2, kdiss)
            (; iter, E_ratio, spectra) = simulate(prob_diss, NoForcing(), dissipation; callback)
            @test iter.vL ≈ iter.vs + iter.vdiss
            @test all(>(0), ε_diss_time)  # energy dissipation is positive
            # @test all(<(0), diff(energy) ./ diff(times))  # energy is actually lost
            @test energy[end] - energy[begin] < 0
            # Chosen dissipation rate corresponds quite well to actual dissipation rate.
            ε_diss_mean = sum(ε_diss_time) / length(ε_diss_time)
            @test ε_diss_mean ≈ dissipation.ε_target rtol=0.15
            plots && plot_spectra(spectra; title = "SmallScaleDissipationBS (constant ε_target)")
        end

        @testset "Forcing + dissipation (DissipationBS)" begin
            dissipation = @inferred DissipationBS(; ε_target = 0.01)
            forcing = @inferred FourierBandForcingBS(; ε_target = 0.05, kmin = 0.1, kmax = 2.5)
            (; iter, E_ratio, spectra) = simulate(prob_diss, forcing, dissipation; callback)
            ε_diss_mean = sum(ε_diss_time) / length(ε_diss_time)
            @test ε_diss_mean ≈ dissipation.ε_target rtol=0.15
            let
                ks, fluxes = @inferred Diagnostics.energy_flux(iter, 8; quad = GaussLegendre(3))
                @test length(ks) ≤ 8
                @test length(fluxes) == 4
                @test hasproperty(fluxes, :vs)
                @test hasproperty(fluxes, :vinf)
                @test hasproperty(fluxes, :vf)
                @test hasproperty(fluxes, :vdiss)
            end
            plots && plot_spectra(spectra; title = "Forcing + dissipation")
        end

        @testset "Forcing + dissipation (SmallScaleDissipationBS)" begin
            dissipation = @inferred SmallScaleDissipationBS(; ε_target = 0.01, kdiss)
            forcing = @inferred FourierBandForcingBS(; ε_target = 0.05, kmin = 0.1, kmax = 2.5)
            (; iter, E_ratio, spectra) = simulate(prob_diss, forcing, dissipation; callback)
            @test iter.vL ≈ iter.vs + iter.vdiss + iter.vf
            ε_diss_mean = sum(ε_diss_time) / length(ε_diss_time)
            @test ε_diss_mean ≈ dissipation.ε_target rtol=0.15
            plots && plot_spectra(spectra; title = "Forcing + dissipation")
        end

        for backend_gpu in BACKENDS_GPU
            @testset "Forcing + dissipation ($backend_gpu, SmallScaleDissipationBS)" begin
                backend_long = NonuniformFFTsBackend(backend_gpu; σ = 1.5, m = HalfSupport(4))
                backend_short = CellListsBackend(backend_gpu)
                params_gpu = generate_biot_savart_parameters(Float64; L = 2π, rcut = 2π / 3, aspect, backend_long, backend_short)
                prob_gpu = VortexFilamentProblem(fs_diss, (zero(tmax), tmax), params_gpu)
                dissipation = @inferred SmallScaleDissipationBS(; ε_target = 1e-4, kdiss)
                forcing = @inferred FourierBandForcingBS(; ε_target = 2e-4, kmin = 0.1, kmax = 2.5)
                (; iter, E_ratio, spectra) = simulate(prob_gpu, forcing, dissipation; callback)
                @test iter.vL ≈ iter.vs + iter.vdiss + iter.vf
                ε_diss_mean = sum(ε_diss_time) / length(ε_diss_time)
                @test ε_diss_mean ≈ dissipation.ε_target rtol=0.15
                plots && plot_spectra(spectra; title = "Forcing + dissipation ($backend_gpu)")
            end
        end

        @testset "SmallScaleDissipationBS: Error if kdiss is too large" begin
            dissipation = @inferred SmallScaleDissipationBS(; ε_target = 0.1, kdiss = 10000)
            @test_throws "dissipative wavenumber (kdiss = $(dissipation.kdiss)) is too large" simulate(prob_diss, NoForcing(), dissipation; callback)
        end
    end
end

@testset "Forcing and dissipation (2D)" begin
    plots = false
    Γ = 3.0
    Ls = (2π, 3π)
    rcut = min(Ls...) / 10
    splitting = GaussianSplitting(; Ls, rtol = 1.0e-6, rcut)
    params = ParamsPointVortex(Γ; splitting)
    rng = StableRNG(4242)
    nvortices = 256
    vortices = generate_point_vortices(rng, nvortices, Ls; neutral = true)
    tmax = 1.0
    ℓ = sqrt(prod(params.Ls) / length(vortices))
    dt = 1.0e-3 * ℓ^2 / params.Γ
    prob = PointVortexProblem(vortices, tmax, params)

    @testset "FourierBandForcingBS" begin
        options = (
            (; ε_target = 20.0),
            (; α = 10.0),
        )
        @testset "$opts" for opts in options
            forcing = FourierBandForcingBS(; kmin = 2.01, kmax = 4.01, opts...)
            iter = @inferred init(prob, RK4(); forcing, dt)
            check_fourier_forcing_bs(iter)
            @test iter.vL ≈ iter.vs + iter.vf
            ks_flux, fluxes = @inferred Diagnostics.energy_flux(iter, 1.0:1.0:8.0)
            ε_inj_actual = fluxes.vf[4] - fluxes.vf[2]  # actually injected at forcing scales k ∈ (2, 4]
            if forcing.ε_target > 0
                @test ε_inj_actual ≈ forcing.ε_target rtol = 1.0e-6
            else
                @test ε_inj_actual > 0
            end
            if plots
                let plt = lineplot(ks_flux, fluxes.vf)
                    hline!(plt, forcing.ε_target)
                    vline!(plt, forcing.kmin)
                    vline!(plt, forcing.kmax)
                    display(plt)
                end
            end
        end
    end

    @testset "SmallScaleDissipationBS" begin
        options = (
            (; ε_target = 20.0),
            (; α = 10.0),
        )
        @testset "$opts" for opts in options
            dissipation = SmallScaleDissipationBS(; kdiss = 10, opts...)
            iter = @inferred init(prob, RK4(); dissipation, dt)
            @test iter.vL ≈ iter.vs + iter.vdiss
            ks_flux, fluxes = @inferred Diagnostics.energy_flux(iter, 1.0:1.0:16.0)
            ε_diss_total = -Diagnostics.energy_injection_rate(iter, iter.vdiss)  # total energy dissipation rate by vdiss
            ε_diss_small = ε_diss_total - fluxes.vdiss[Int(dissipation.kdiss)]   # dissipation rate at targeted scales
            # @show ε_diss_small
            if dissipation.ε_target != 0
                @test dissipation.ε_target ≈ ε_diss_small
            else
                @test ε_diss_small > 0
            end
            if plots
                let plt = lineplot(ks_flux, fluxes.vdiss)
                    hline!(plt, dissipation.ε_target)
                    vline!(plt, dissipation.kdiss)
                    display(plt)
                end
            end
        end
    end

    for backend in (CPU(), BACKENDS_GPU...)
        @testset "FourierBandForcingBS + SmallScaleDissipationBS ($backend)" begin
            params = ParamsPointVortex(
                Γ;
                splitting, backend_short = CellListsBackend(backend), backend_long = NonuniformFFTsBackend(backend),
            )
            prob = PointVortexProblem(vortices, tmax, params)
            forcing = FourierBandForcingBS(; kmin = 2.01, kmax = 4.01, ε_target = 20.0)
            dissipation = SmallScaleDissipationBS(; kdiss = 10, ε_target = 10.0)
            iter = @inferred init(prob, RK4(); forcing, dissipation, dt)
            @test iter.vL ≈ iter.vs + iter.vdiss + iter.vf
            ks_flux, fluxes = @inferred Diagnostics.energy_flux(iter, 1.0:1.0:16.0)
            ε_inj = fluxes.vf[4] - fluxes.vf[2]  # energy injection rate at targeted scales
            # @show ε_inj
            @test ε_inj ≈ forcing.ε_target
            ε_diss_total = -Diagnostics.energy_injection_rate(iter, iter.vdiss)  # total energy dissipation rate by vdiss
            ε_diss_small = ε_diss_total - fluxes.vdiss[Int(dissipation.kdiss)]   # dissipation rate at targeted scales
            @test dissipation.ε_target ≈ ε_diss_small
            if plots
                let plt = lineplot(ks_flux, fluxes.vf)
                    lineplot!(plt, ks_flux, fluxes.vdiss)
                    hline!(plt, forcing.ε_target)
                    hline!(plt, dissipation.ε_target)
                    vline!(plt, dissipation.kdiss)
                    vline!(plt, forcing.kmin)
                    vline!(plt, forcing.kmax)
                    display(plt)
                end
            end
        end
    end

end
