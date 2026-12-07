const LIVE_PLOTS = true  # change this to disable "live" plots while simulation runs

using VortexPasta
using VortexPasta.BiotSavart
using VortexPasta.BiotSavart: Vec2
using VortexPasta.Timestepping
using VortexPasta.Diagnostics
using AcceleratedKernels: AcceleratedKernels as AK
using StableRNGs: StableRNG
using StaticArrays: SVector
using LinearAlgebra: mul!, normalize
using FFTW
using DSP: DSP  # for Fourier analysis / window functions
using HDF5: HDF5
using TimerOutputs
using ColorTypes: RGB, RGBA, HSL, Lab
using GLMakie

# If the parameters are correctly chosen, this generates a perfectly regular triangular
# lattice (made of equilateral triangles).
# For this, a good choice is Ly = Lx * sqrt(3) / 2 and ny = nx.
function generate_triangular_lattice(Ls, nx::Integer, ny::Integer = nx)
    Lx, Ly = Ls
    nvortices = nx * ny
    T = eltype(Ls)
    nvortices == 1 && return [Lx / 2], [Ly / 2]
    @assert nx * ny == nvortices
    xgrid = range(0, Lx; length = 2 * nx + 1)  # 2 * nx locations
    ygrid = range(0, Ly; length = 1 * ny + 1)
    xgrid = xgrid .+ (xgrid[2] / 2)  # coordinate shift (just so vortices are not right on the boundaries)
    ygrid = ygrid .+ (ygrid[2] / 2)  # coordinate shift (just so vortices are not right on the boundaries)
    points = Vector{Vec2{T}}(undef, nvortices)
    n = 0
    for j in 1:ny
        y = ygrid[j]
        for i in 1:nx
            x = xgrid[2i - isodd(j)]
            n += 1
            points[n] = Vec2(x, y)
        end
    end
    @assert n == nvortices
    points
end

# Retrieve Fourier-space velocity from simulation cache, and use it to evaluate a
# coarse-grained (Gaussian-filtered) velocity on a regular grid in physical space.
# Here both `us` and `us_hat` will be modified and to contain the coarse-grained velocity in
# physical and Fourier spaces.
# Moreover, `ℓ` is the filtering scale and `plan_c2r` is a complex-to-real 2D FFT plan.
function coarse_grained_velocity_on_grid!(us::NTuple{2}, us_hat::NTuple{2}, ℓ::Real, cache::BiotSavart.PointVortexCache, plan_c2r)
    # 1. Get data from BS cache
    (; field, wavenumbers, state) = BiotSavart.get_longrange_field_fourier(cache)
    @assert state.quantity == :velocity && state.smoothing_scale == 0  # cache currently contains the unfiltered velocity
    size.(field) == size.(us_hat) || throw(ArgumentError("wrong size of us_hat"))

    # 2. Compute coarse-grained velocity in Fourier space
    inds = CartesianIndices(us_hat[1])
    ℓ²_half = ℓ * ℓ / 2
    AK.foreachindex(inds) do I
        @inbounds begin
            k⃗ = SVector(map(getindex, wavenumbers, Tuple(I)))  # = (kx, ky)
            k² = sum(abs2, k⃗)
            û = SVector(map(w -> @inbounds(w[I]), field))  # = v̂(k⃗)
            g = exp(-k² * ℓ²_half)  # Gaussian filter
            for d in eachindex(us_hat)
                us_hat[d][I] = g * û[d]
            end
        end
    end

    # 3. Inverse FFT
    for d in eachindex(us, us_hat)
        mul!(us[d], plan_c2r, us_hat[d])
    end

    us
end

# Add transparency to opaque colourmap (white is transparent)
function to_transparent_colourmap!(cmap::AbstractVector{<:RGBA})
    for i in eachindex(cmap)
        hsl = HSL(cmap[i])
        alpha = 1 - hsl.l  # set transparency = 1 - luminance (white is transparent)
        # lab = Lab(cmap[i])
        # alpha = 1 - lab.l / 100
        cmap[i] = RGBA(hsl, alpha)
    end
    cmap
end

# Case of a 3D field
function results_to_vtkhdf(filename, coords::NTuple{3, AbstractRange}, datasets::Pair{String}...)
    dims = map(length, coords)
    HDF5.h5open(filename, "w") do io
        gtop = HDF5.create_group(io, "VTKHDF")
        attrs = HDF5.attributes(gtop)
        attrs["Version"] = [2, 2]  # VTKHDF format version
        attrs["Type"] = "ImageData"
        attrs["WholeExtent"] = [0, dims[1] - 1, 0, dims[2] - 1, 0, dims[3] - 1]
        attrs["Origin"] = collect(map(first, coords))
        attrs["Spacing"] = collect(map(step, coords))
        attrs["Direction"] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
        gpoint = HDF5.create_group(gtop, "PointData")
        for (name, data) in datasets
            gpoint[name] = data
        end
    end
end

# Case of a 2D field
function results_to_vtkhdf(filename, coords_in::NTuple{2, AbstractRange{T}}, datasets::Pair{String}...) where {T}
    zs = zero(T):zero(T)
    coords = (coords_in..., zs)
    dims = map(length, coords)
    HDF5.h5open(filename, "w") do io
        gtop = HDF5.create_group(io, "VTKHDF")
        attrs = HDF5.attributes(gtop)
        attrs["Version"] = [2, 2]  # VTKHDF format version
        attrs["Type"] = "ImageData"
        attrs["WholeExtent"] = [0, dims[1] - 1, 0, dims[2] - 1, 0, dims[3] - 1]
        attrs["Origin"] = collect(map(first, coords))
        attrs["Spacing"] = collect(map(step, coords))
        attrs["Direction"] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
        gpoint = HDF5.create_group(gtop, "PointData")
        for (name, data) in datasets
            field_to_vthkdf(gpoint, name, data)
        end
    end
end

# Write 2D scalar field
function field_to_vthkdf(g, name, u::AbstractMatrix)
    g[name] = u
end

# Write 2D vector field
function field_to_vthkdf(g, name, us::NTuple{N, AbstractMatrix{T}}) where {N, T}
    dims = size(us[1])
    datatype = HDF5.datatype(T)
    dataspace = HDF5.dataspace((N, dims...))
    dset = HDF5.create_dataset(g, name, datatype, dataspace)
    for n in 1:N
        dset[n, :, :] = us[n]
    end
    nothing
end

# Analyse simulation results
function analyse_tkachenko_waves_2D(results)
    (; u_xy_2D, times_field2D, params, Ω, ℓ) = results
    (; Ls, Ns) = params.splitting
    Nx, Ny = Ns
    Lx, Ly = Ls
    Nt = length(times_field2D)
    Lt = times_field2D[end] + times_field2D[begin + 1] - 2 * times_field2D[begin]

    us = reshape(copy(u_xy_2D), Nx, Ny, Nt)  # velocities in physical space (x, y, t)

    # Apply window function over temporal dimension
    window = DSP.Windows.hanning(Nt)
    us .*= reshape(window, 1, 1, Nt)

    # Transform to Fourier space (kx, ky, ω)
    fft!(us)
    us ./= length(us)  # normalise FFT

    us_abs2 = abs2.(fftshift(us))
    us_log10 = log10.(us_abs2)
    kx = fftshift(fftfreq(Nx, 2π * Nx / Lx))
    ky = fftshift(fftfreq(Ny, 2π * Ny / Ly))
    ωs = fftshift(fftfreq(Nt, 2π * Nt / Lt))

    c_tkachenko = sqrt(params.Γ * Ω / (8π))

    kx_plot = kx .* ℓ
    ky_plot = ky .* ℓ
    ωs_plot = ωs ./ Ω

    opts_tkachenko = (; color = :orange, linestyle = :dash)
    colormap = reverse(Makie.to_colormap(:oslo))
    # colormap = Makie.to_colormap(:binary)
    to_transparent_colourmap!(colormap)
    # colorrange = (-20, -10)

    # Choose colour range
    umax = ceil(maximum(us_log10))
    colorrange = (umax - 5, umax)

    kmax_plot = 2.0
    ωmax_plot = c_tkachenko * (kmax_plot / ℓ) / Ω

    fig = Figure(size = (1400, 500))
    let gl = fig[1, 1]
        let ax = Axis3(gl[1, 1]; xlabel = L"k_x \ell", ylabel = L"k_y \ell", zlabel = L"\omega / \Omega")
            ax.limits = ((-kmax_plot, +kmax_plot), (-kmax_plot, +kmax_plot), (-ωmax_plot, +ωmax_plot))
            vol = volume!(
                ax, kx_plot[begin] .. kx_plot[end], ky_plot[begin] .. ky_plot[end], ωs_plot[begin] .. ωs_plot[end], us_log10;
                colormap,
                colorrange,
                algorithm = :mip,
                interpolate = false,
                transparency = true,
            )
            Colorbar(gl[0, 1], vol; label = L"\log_{10} |\hat{u}|^2", vertical = false)
            # local ωs_tkachenko = map(Iterators.product(kx, ky)) do (kx, ky)
            #     k_perp = sqrt(kx^2 + ky^2)  # horizontal wavenumber
            #     c_tkachenko * k_perp
            # end
            # surface!(ax, kx_plot, ky_plot, ωs_tkachenko ./ Ω; alpha = 0.5)
        end
        let ax = Axis(gl[2, 1]; aspect = DataAspect(), xlabel = L"k_x \ell", ylabel = L"k_y \ell")
            # k_wanted = 3 * 2π / Lx
            # ω_wanted = k_wanted * c_tkachenko
            ω_wanted = Ω / 8
            # i = searchsortedlast(ωs, 0) + 4  # plot 4th smallest positive frequency
            i = searchsortedlast(ωs, ω_wanted)
            ω_slice = ωs[i]
            ω_norm = round(ω_slice / Ω; digits = 3)
            k_tkachenko = ω_slice / c_tkachenko  # radius of Thackenko dispersion relation
            ax.title = L"\omega / \Omega \approx %$ω_norm"
            klim = 2 * k_tkachenko * ℓ
            ax.limits = ((-klim, klim), (-klim, klim))
            # @assert kx[i] == 0
            @views heatmap!(
                ax, kx_plot, ky_plot, us_log10[:, :, i];
                colormap, colorrange,
            )
            lines!(ax, Circle(Point2f(0, 0), k_tkachenko * ℓ); opts_tkachenko...)
        end
    end
    let gl = fig[1, 2]
        let ax = Axis(gl[1, 1]; xlabel = L"k_x \ell", ylabel = L"\omega / \Omega")
            ax.limits = ((-kmax_plot, +kmax_plot), (-ωmax_plot, +ωmax_plot))
            ax.title = L"k_y = 0"
            j = searchsortedlast(ky, 0)
            @assert ky[j] == 0
            @views heatmap!(
                ax, kx_plot, ωs_plot, us_log10[:, j, :];
                colormap, colorrange,
            )
            local ωs_tkachenko = c_tkachenko * kx
            lines!(ax, kx_plot, +ωs_tkachenko ./ Ω; opts_tkachenko...)
            lines!(ax, kx_plot, -ωs_tkachenko ./ Ω; opts_tkachenko...)
        end
        let ax = Axis(gl[2, 1]; xlabel = L"k_y \ell", ylabel = L"\omega / \Omega")
            ax.limits = ((-kmax_plot, +kmax_plot), (-ωmax_plot, +ωmax_plot))
            ax.title = L"k_x = 0"
            i = searchsortedlast(kx, 0)
            @assert kx[i] == 0
            @views heatmap!(
                ax, ky_plot, ωs_plot, us_log10[i, :, :];
                colormap, colorrange,
            )
            local ωs_tkachenko = c_tkachenko * ky
            lines!(ax, ky_plot, +ωs_tkachenko ./ Ω; opts_tkachenko...)
            lines!(ax, ky_plot, -ωs_tkachenko ./ Ω; opts_tkachenko...)
        end
    end
    fig

    # Return spatiotemporal spectrum as VTKHDF file for ParaView
    results_to_vtkhdf("spatiotemporal_spectrum.vtkhdf", (kx, ky, ωs), "us_abs2" => us_abs2)

    fig
end

## Set-up simulation

T = Float64
Lx = T(2π)
Ly = Lx * sqrt(3) / 2
Ls = (Lx, Ly)
Γ = 2.0

backend = CPU()
backend_short = CellListsBackend(backend)
backend_long = NonuniformFFTsBackend(backend; σ = 2.0, m = HalfSupport(4))
splitting = GaussianSplitting(; Ls, rcut = Lx / 16, β = 4.0)
params = ParamsPointVortex(; Γ, splitting, backend_short, backend_long)

nvortices_x = 64
nvortices_y = nvortices_x
points = generate_triangular_lattice(Ls, nvortices_x, nvortices_y)
signs = fill(UP, length(points))  # all positive
vortices = PointVortexState(points, signs)

ℓ = sqrt(prod(params.Ls) / length(points))
Ω = params.Γ / (2 * ℓ^2)

# Random perturbation
# rng = StableRNG(42)
# Axy_rms = ℓ / 100
# for i in eachindex(points)
#     points[i] += Axy_rms * randn(rng, Vec2{T})
# end

# Perturb a single vortex
# let i = length(vortices) ÷ 3
#     points[i] += Vec2(ℓ / 10, ℓ / 10)
# end

# Perturb a single layer of vortices
# let i = length(points) ÷ 3
#     x = points[i].x
#     for j in eachindex(points)
#         if points[j].x ≈ x
#             points[j] += Vec2(ℓ / 100, 0)
#         end
#     end
# end

# Perturb a single mode
# let kx = 2 * 2π / Lx, ky = 3 * 2π / Ly, A = ℓ / 100
#     for i in eachindex(points)
#         x, y = points[i]
#         points[i] += A * Vec2(cos(kx * x), cos(ky * y))
#     end
# end

# Localised perturbation
let σ = 2 * ℓ, A = ℓ / 5, x⃗₀ = Vec2(Lx / 2, Ly / 2)
    # Make sure the perturbation centre is right on a point vortex
    local dmin, j = findmin(x⃑ -> sum(abs2, x⃑ - x⃗₀), points)
    x⃗₀ = points[j]
    for i in eachindex(points)
        r⃗ = points[i] - x⃗₀
        r² = sum(abs2, r⃗)
        points[i] += A * (r⃗ / σ) * exp(-r² / (2 * σ^2))
    end
end

# Initialise arrays and FFT plan for obtaining coarse-grained velocity field in physical space
(; Ns) = params.splitting
Ns_hat = (Ns[1] ÷ 2 + 1, Ns[2])  # grid size in Fourier space
us_hat = map(_ -> Array{Complex{T}}(undef, Ns_hat), Ns_hat)  # (ux, uy, uz) arrays in Fourier space
us = map(_ -> Array{T}(undef, Ns), Ns)  # (ux, uy, uz) arrays in physical space
plan_fft_c2r = FFTW.plan_brfft(us_hat[1], Ns[1]; flags = FFTW.MEASURE)  # plan for complex-to-real FFT
dx = Ls[1] / Ns[1]
ℓ_filt = 3.0 * dx  # filtering scale; ensures that field falls below epsilon machine at k = kmax

## Run simulation

nrotations = 100
step_field2D = 1  # every how many steps to save a coarse-grained velocity field snapshot
Trot = 2π / Ω  # rotation period
Tsim = nrotations * Trot
dt = Trot * 0.25
prob = PointVortexProblem(vortices, Tsim, params)
iter = init(prob, Vern8(); dt)
E₀ = Diagnostics.kinetic_energy(iter)
energy = [E₀]
u_xy_2D = ComplexF64[]  # will contain velocity field (w = ux + im * uy) over a 2D plane (x, y) at selected timesteps (every step_field2D)
times_field2D = Float64[]

if LIVE_PLOTS
    # Visualise simulation in real time
    points_obs = Observable(iter.vortices.points)
    ψs_obs = Observable(iter.ψs)
    time_obs = Observable(iter.t)
    nrot_obs = lift(t -> round(t * Ω / 2π; digits = 3), time_obs)
    title = lift(nrot -> rich("tΩ/2π = $nrot"), nrot_obs)
    colorrange = let
        ψ_min, ψ_max = extrema(iter.ψs)
        dψ = ψ_max - ψ_min
        (ψ_min - dψ / 10, ψ_max + dψ / 10)
    end
    fig = Figure()
    ax = Axis(fig[1, 1]; aspect = DataAspect())
    Label(fig[1, 1, TopRight()], title; width = 100, halign = :left)
    # text!(box, 0.0, 0.0; text = title, space = :relative)
    hidespines!(ax)
    hidedecorations!(ax)
    wireframe!(ax, Rect(0, 0, prob.p.Ls...); color = (:gray, 0.5))
    sc = scatter!(
        ax, points_obs;
        # color = :black,
        color = ψs_obs,
        colorrange,
        markersize = ℓ, markerspace = :data, strokewidth = 0.5, colormap = :RdYlBu,
    )
    Colorbar(fig[2, 1], sc; vertical = false, flipaxis = false, label = "Streamfunction")
    fig
end

##

outdir = "output"
mkpath(outdir)
tsf = TimeSeriesFile()
tsf_grid = TimeSeriesFile()

while iter.t < iter.prob.tspan[2]
    local (; t, nstep) = iter
    local (; Ls, Ns) = iter.prob.p.splitting
    if nstep % step_field2D == 0
        @timeit iter.to "Coarse-grained velocity" begin
            # Compute velocity on grid
            coarse_grained_velocity_on_grid!(us, us_hat, ℓ_filt, iter.cache_bs, plan_fft_c2r)
            cd(outdir) do
                xs = range(0, Ls[1]; length = Ns[1] + 1)[1:(end - 1)]
                ys = range(0, Ls[2]; length = Ns[2] + 1)[1:(end - 1)]
                fname = "velocity_$(nstep).vtkhdf"
                results_to_vtkhdf(fname, (xs, ys), "velocity" => us)
                tsf_grid[t] = fname
                save("velocity.vtkhdf.series", tsf_grid)
            end
            # Store values
            push!(times_field2D, t)
            istart = lastindex(u_xy_2D)
            resize!(u_xy_2D, length(u_xy_2D) + length(us[1]))
            for j in axes(us[1], 2), i in axes(us[1], 1)
                u_xy_2D[istart += 1] = us[1][i, j] + im * us[2][i, j]
            end
        end
    end
    if nstep % 1 == 0
        if LIVE_PLOTS
            @timeit iter.to "Update plots" begin
                time_obs[] = iter.t
                notify(ψs_obs)
                notify(points_obs)  # update plot
            end
        end
        E = Diagnostics.kinetic_energy(iter)
        push!(energy, E)
        @show iter.nstep, iter.t / Trot, iter.dt, (E - E₀) / E₀
    end
    if nstep % 1 == 0
        @timeit iter.to "Save checkpoint" cd(outdir) do
            fname = "vortices_$(iter.nstep).vtkhdf"
            save_checkpoint(fname, iter) do io
                io["streamfunction"] = iter.ψs
                io["velocity"] = iter.vs
            end
            tsf[iter.t] = fname
            save("vortices.vtkhdf.series", tsf)
        end
    end
    step!(iter)
end

## Analyse results

results = (; u_xy_2D, times_field2D, params, Ω, ℓ)
analyse_tkachenko_waves_2D(results)
