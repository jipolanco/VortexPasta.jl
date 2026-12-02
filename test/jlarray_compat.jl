# This adds compatibility between JLArray and FFTW.
# Can be `include`d in tests based on JLArrays.

using JLArrays
using LinearAlgebra: LinearAlgebra, mul!, ldiv!
using AbstractFFTs
using FFTW

as_cpu_array(u::JLArray) = unsafe_wrap(Array, pointer(u), size(u))

struct JLFFTPlan{T, Plan <: AbstractFFTs.Plan{T}} <: AbstractFFTs.Plan{T}
    plan::Plan
end

Base.:*(p::JLFFTPlan, u::JLArray) = JLArray(p.plan * as_cpu_array(u))

function LinearAlgebra.mul!(v::JLArray, p::JLFFTPlan, u::JLArray)
    mul!(as_cpu_array(v), p.plan, as_cpu_array(u))
    v
end

AbstractFFTs.inv(p::JLFFTPlan) = JLFFTPlan(inv(p.plan))

FFTW.plan_rfft(u::JLArray, args...; kwargs...) = JLFFTPlan(FFTW.plan_rfft(as_cpu_array(u), args...; kwargs...))
FFTW.plan_brfft(u::JLArray, d::Integer, args...; kwargs...) = JLFFTPlan(FFTW.plan_brfft(as_cpu_array(u), d, args...; kwargs...))
