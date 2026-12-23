include(joinpath(@__DIR__,"..","list_fct.jl"))
include("list_fct_quadruplets.jl")

################# First row of Table 3 #################

#### Co-periodic eigenvalue close to -iω₊(18) and -iω₋(20), where the modes are translated by 18
μ = I"18" ; K0 = 24 ; K1 = 34
radii(i,σ) = I"0.05",I"0.07",-ii*I"0.05"

branch = []
λ = 0.216-92.6137im
for n = 18:42
    append!(branch,continuation(0,interval(n)/I"1000",interval(n+1)/I"1000",λ,μ,radii,K0,K1))
    global λ = mid(last_center(branch[end]))
end

growth = minimum(inf(real_part(D)) for D in branch)
q = maximum(sup(D.q) for D in branch)
@assert junctions(branch) && length(branch) == 25 && growth > sup(I"0.16566") && q < inf(I"0.623")
@assert inf(m̄-I"0.018"^2) > sup(I"0.02460")
println(length(branch)," subintervals   q ≤ ",q,"   Re λ > ",growth," for 0.018 ≤ ϵ ≤ 0.043")
