include(joinpath(@__DIR__,"..","list_fct.jl"))
include("list_fct_resonance.jl")

################# Lemma 7.1 #################

μ_star,λ_star = resonance()
println("μ_* ∈ ",μ_star,"   Im λ_* ∈ ",imag(λ_star))


################# Proposition 7.2 #################

K0 = 13 ; K1 = 16 ; N = 400
r = I"0.1" ; ρ = I"0.3" ; Δ = -ii*I"5"/I"16"
z_star = I"23"/I"20"+ii*I"7"/I"50"

q = 0.0
d = 0.0
for n = 1:N
    problem = divided_problem(interval(n-1)/interval(20N),interval(n)/interval(20N),K0,K1,μ_star,λ_star)
    D = gershgorin(problem,mid(z_star),r,ρ,Δ)
    global q = max(q,sup(D.q))
    global d = max(d,sup(abs(D.z[1]-z_star)))
end

#### B_r(z₀) ⊂ B_{1/5}(z_*) ⊂ B_ρ(z₀) on each subinterval, so that Re z(ϵ) > 19/20
@assert q < inf(I"0.694")
@assert sup(interval(d)+r) < inf(I"0.2") && sup(interval(d)+I"0.2") < inf(ρ)
println("q ≤ ",q,"   |z₀-z_*| ≤ ",d)
println("Re λ(ϵ) > 486.4ϵ² for 0 < ϵ ≤ 1/20")

#### Growth rate as ϵ → 0
r = I"1"/I"4750"
D = gershgorin(divided_problem(I"0",I"1e-8",K0,K1,μ_star,λ_star),mid(z_star),r,ρ,Δ)
growth = I"512"*real_part(D)
@assert sup(D.q) < inf(I"0.356") && sup(abs(D.z[1]-z_star)+I"0.2") < inf(ρ)
@assert sup(I"624.52") < inf(growth) && sup(growth) < inf(I"624.74")
println("q ≤ ",sup(D.q),"   Re λ(ϵ)/ϵ² ∈ ",growth," for 0 < ϵ ≤ 1e-8")
