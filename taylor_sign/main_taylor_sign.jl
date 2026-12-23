include(joinpath(@__DIR__,"..","list_fct.jl"))
include("list_fct_taylor.jl")

################# Theorem 1.2 (i) #################

#### The Taylor coefficient is negative at the crest for m ≤ 0.02455

@assert inf(m̄-ϵ_fct(-I"0.89")^2) > sup(I"0.02455")
upper = [crest(0,partition(-I"0.89",I"1",1024),16) ; [crest(i,partition(i,64),20) for i = 1:9]]
@assert maximum(upper) < inf(-I"1.66e-3")
println("(Wb)(0) ≤ ",maximum(upper)," for m ≤ 0.02455")


################# Theorem 1.2 (ii) #################

#### The Taylor coefficient is positive on the free surface for 0.02456 ≤ m ≤ m̄

@assert sup(m̄-ϵ_fct(-I"0.8914")^2) < inf(I"0.02456")
lower = surface(0,partition(-I"1",-I"0.8914",256),16)
@assert lower > sup(I"4.18e-4")
println("Wb ≥ ",lower," for 0.02456 ≤ m ≤ m̄")


################# Remark 8.1 #################

#### The integral of χ/θ² on [0,x₁] is negative for m ≤ 0.02455
x1 = I"0.01"
bounds = [inclination(0,partition(-I"0.89",I"1",4096),x1) ; [inclination(i,partition(i,256),x1) for i = 1:9]]
upper = maximum(first.(bounds))
@assert upper < inf(-I"3.9486e-6") && minimum(b[2] for b in bounds) > sup(I"1.0444") && minimum(b[3] for b in bounds) > 0
println("The integral of χ/θ² on [0,x₁] is smaller than ",upper," for m ≤ 0.02455")

#### b is positive for 0.02456 ≤ m ≤ m̄, using the approximations of Section 7.1
ϵ = [I"0.019184"*interval(n)/I"128" for n = 0:128]
@assert sup(m̄-ϵ[end]^2) < inf(I"0.02456")
lower = minimum(lower_bound(range_t(coefficients_ab(steady_wave(0,ϵ[n],ϵ[n+1]),32)[2])) for n = 1:128)
@assert lower > sup(I"1.1902e-4")
println("b ≥ ",lower," for 0.02456 ≤ m ≤ m̄")
