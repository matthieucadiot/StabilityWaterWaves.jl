include(joinpath(@__DIR__,"..","list_fct.jl"))
include("list_fct_resonance.jl")

#### K₁, K₀, number of subintervals, and bounds on q and Re λ in Table 2
table = [( 55,32,110,I"0.589",I"1.330"),
         ( 68,36, 44,I"0.676",I"7.693"),
         ( 79,40, 34,I"0.652",I"8.981"),
         ( 91,42, 30,I"0.664",I"9.771"),
         (101,44, 25,I"0.680",I"10.265"),
         (111,46, 22,I"0.689",I"10.571"),
         (119,50, 20,I"0.706",I"10.752"),
         (127,52, 20,I"0.719",I"10.847"),
         (135,54, 20,I"0.728",I"10.872")]

r = I"0.06" ; ρ = I"0.08" ; Δ = -ii*I"0.08"


################# Eigenvalue λ = λ_*+512ϵ²z of Proposition 7.2 at ϵ = 1/20 #################

μ_star,λ_star = resonance()
ϵ = I"0.05"
D = gershgorin(divided_problem(ϵ,ϵ,13,16,μ_star,λ_star),1.15+0.14im,I"0.001",I"0.3",-ii*I"5"/I"16")
@assert sup(D.q) < inf(I"0.570") && sup(abs(D.z[1]-I"23"/I"20"-ii*I"7"/I"50")+I"0.2") < inf(D.ρ)
D = (;z=[λ_star+I"512"*ϵ^2*D.z[1],zero(ii)],r=I"512"*ϵ^2*D.r,ρ=I"512"*ϵ^2*D.ρ)


################# Theorem 7.3 #################

#### The modes are translated by 17
μ = I"17"+μ_star

for i = 0:8
    K1,K0,N,q_table,growth_table = table[i+1]
    σ = i == 0 ? [ϵ+(ϵ0-ϵ)*interval(n)/interval(N) for n = 0:N] : [-interval(i)/I"10"-interval(n)/interval(10N) for n = 0:N]
    q = 0.0
    growth = Inf
    for n = 1:N
        a,b = coefficients_ab(steady_wave(i,σ[n],σ[n+1]),K0)
        λ = mid(last_center(D))
        D′ = gershgorin(undivided_problem(a,b,μ,K1,λ),λ,r,ρ,Δ)
        @assert sup(D′.q) < 1 && junctions([D,D′]) && sup(imag_part(D′)) < -65
        q = max(q,sup(D′.q))
        growth = min(growth,inf(real_part(D′)))
        global D = D′
    end
    @assert q < inf(q_table) && growth > sup(growth_table)
    println(i == 0 ? "[1/20,ϵ0]" : "[-0.$(i+1),-0.$i]","   K1 = ",K1,"   K0 = ",K0,"   ",N," subintervals   q ≤ ",q,"   Re λ > ",growth)
end
