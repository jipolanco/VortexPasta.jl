# Load one or more vortex filament checkpoints (in VTKHDF format) and save a new VTKHDF file
# containing the corresponding coarse-grained velocity (or vorticity) field on a regular grid.
# 
# Parameters should be set within the main() function.

# Activate shared environment where packages will be installed.
# This can be convenient if we haven't created an environment with all required packages.
# using Pkg
# Pkg.activate("VortexPastaScripts"; shared = true)
# Pkg.add(
#     [
#         "AbstractFFTs",
#         "AcceleratedKernels",
#         "FFTW",
#         "HDF5",
#         "LinearAlgebra",
#         "VortexPasta",
#     ]
# )

using AbstractFFTs
using KernelAbstractions: KernelAbstractions as KA
using FFTW
using HDF5
using LinearAlgebra: mul!, ×
using VortexPasta
using VortexPasta.BiotSavart
using VortexPasta.FilamentIO
using VortexPasta.Filaments

function fields_to_vtkhdf(filename, coords::NTuple{3, AbstractRange}, datasets::Pair{String}...)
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
    nothing
end

# Write 2D or 3D scalar field
function field_to_vthkdf(g, name, u::AbstractMatrix)
    g[name] = u
end

# Write 2D or 3D vector field
function field_to_vthkdf(g, name, us::NTuple{N, AbstractArray{T}}) where {N, T}
    dims = size(us[1])
    datatype = HDF5.datatype(T)
    dataspace = HDF5.dataspace((N, dims...))
    dset = HDF5.create_dataset(g, name, datatype, dataspace)
    colons = map(_ -> Colon(), dims)
    for n in 1:N
        dset[n, colons...] = us[n]
    end
    nothing
end

function fields_from_snapshot(file_out, fs, cache::BiotSavart.BiotSavartCache, us::NTuple{3}, plan_fft_c2r, quantity; ℓ_filt)
    (; params) = cache
    (; Ls, Ns) = params.splitting
    Δx = maximum(Ls ./ Ns)

    quantity in (:velocity, :vorticity) || throw(ArgumentError("quantity should either be :velocity or :vorticity"))

    # Compute velocity in Fourier space
    vs = velocity_on_nodes(cache, fs; shortrange = false)  # skip short-range computations (we only need the long-range part)
    (; field, wavenumbers, state) = BiotSavart.get_longrange_field_fourier(cache)  # retrieve velocity field in Fourier space
    @assert state.quantity == :velocity && state.smoothing_scale == 0  # check that `field` contains the velocity field

    # Filter velocity in Fourier space (this modifies the cache!)
    ℓ² = (ℓ_filt * Δx)^2
    backend = KA.get_backend(field[1])
    KA.foreach_index(backend, CartesianIndices(field[1])) do I
        @inbounds begin
            k⃗ = Vec3(map((ks, i) -> @inbounds(ks[i]), wavenumbers, Tuple(I)))  # = (kx, ky, kz)
            k² = sum(abs2, k⃗)
            filt = exp(-k² * ℓ² / 2)
            û = Vec3(map(u -> @inbounds(u[I]), field))  # Fourier coefficients û(k⃗)

            if quantity == :velocity
                ŵ = û
            elseif quantity == :vorticity
                ŵ = im * (k⃗ × û)
            end

            for d in eachindex(field)
                field[d][I] = filt * ŵ[d]  # coarse-grained field
            end
        end
    end

    # Inverse FFT
    for i in eachindex(field, us)
        mul!(us[i], plan_fft_c2r, field[i])  # us[i] now contains field in physical space
    end

    # (us[1], us[2], us[3]) are scalar 3D fields containing the 3 velocity
    # components in physical space. At this point we may use them for further
    # analysis or save them to a binary file (as done below).

    # Save fields to VTKHDF
    coords = map(Ns, Ls) do N, L
        range(0, L; length = N + 1)[1:N]
    end

    @info "Writing output" file_out
    fields_to_vtkhdf(file_out, coords, string(quantity) => us)

    nothing
end

function read_domain_size(ff::HDF5.File)
    g = nothing
    for name in ("ParamsBiotSavart", "BiotSavartParams")  # this group changed name in a recent VortexPasta.jl version
        if haskey(ff, "/VortexPasta/$name")
            g = HDF5.open_group(ff, "/VortexPasta/$name")
            break
        end
    end
    if g === nothing
        @warn "`/VortexPasta/ParamsBiotSavart` HDF5 group not found; skipping" filename = HDF5.filename(ff)
        return nothing
    end
    Ls = g["Ls"][:]::Vector{Float64}
    @assert length(Ls) == 3
    (Ls[1], Ls[2], Ls[3])
end

read_domain_size(fname::AbstractString) = HDF5.h5open(read_domain_size, fname, "r")

function main()
    ## START OF PARAMETER SECTION ##
    T = Float64        # output precision
    Ns = (128, 128, 128)  # dimensions of output grid (doesn't need to match simulation)
    Ls = (2π, 2π, 2π)  # domain dimensions (should match input files)
    ℓ_filt = 3.0       # coarse-graining filter size (in units of Δx = L / N)
    inputs = String[   # list of files to process
        "../examples/reconnections/output/vortex_rings_coplanar_0.vtkhdf",
    ]
    outdir = "fields"  # output directory (should be different from input!)
    allow_overwrite = true  # allow to overwrite existing files?
    method = QuinticSplineMethod()  # spatial discretisation of vortex lines
    quantity = :velocity   # field to save (:velocity or :vorticity)
    # quantity = :vorticity

    # Alternatively, to process all VTKHDF snapshots in a directory:
    # inputs = String[]
    # pat = r"vortex_rings_coplanar_(\d+)\.vtkhdf$"  # example regex pattern
    # for fname in readdir("../examples/reconnections/output"; join = true)
    #     m = match(pat, fname)
    #     if m !== nothing
    #         push!(inputs, fname)
    #     end
    # end

    ## END OF PARAMETER SECTION ##

    backend = CPU()
    splitting = KaiserBesselSplitting(; Ls = T.(Ls), Ns, rtol = T(1e-6))
    Γ = T(1)     # vortex circulation
    a = T(1e-7)  # vortex core size (doesn't really make a difference for coarse-grained fields)
    params = ParamsBiotSavart(
        Γ;
        a, splitting,
        backend_short = NaiveShortRangeBackend(),  # not used (we only compute the long-range part)
        backend_long = NonuniformFFTsBackend(backend; σ = 1.5, m = HalfSupport(4)),
    )
    cache = BiotSavart.init_cache(params)

    # Allocate arrays which will contain vector fields in physical space
    us = ntuple(d -> Array{T}(undef, Ns), 3)  # = (ux, uy, uz)

    # Complex-to-real FFT plan (Fourier -> physical space)
    plan_c2r = let uhat = BiotSavart.get_longrange_field_fourier(cache).field[1]
        AbstractFFTs.plan_brfft(uhat, Ns[1]; flags = FFTW.ESTIMATE)
    end

    mkpath(outdir)

    for file_in in inputs
        file_out = joinpath(outdir, splitdir(file_in)[2])
        if samefile(file_out, file_in)
            error("input and output files should be different!")
        end
        if !allow_overwrite && isfile(file_out)
            @info "File already exists; skipping" file_out
            continue
        end
        @info "Reading snapshot" file_in
        Ls_file = read_domain_size(file_in)
        if Ls_file !== nothing && Ls_file != Ls
            @warn "Given domain size doesn't match domain size in file. Generated fields may be incorrect." Ls Ls_file Ls_file ./ π
        end
        fs = read_vtkhdf(file_in, T, method)  # read filament geometry
        fields_from_snapshot(file_out, fs, cache, us, plan_c2r, quantity; ℓ_filt = T(ℓ_filt))
    end

    nothing
end

main()
