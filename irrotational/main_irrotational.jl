include(joinpath(@__DIR__,"..","list_fct.jl"))
include("list_fct_existence.jl")
include("list_fct_stability.jl")

################# Proposition 7.8 #################

waves = Dict()
for (m,r0_max,H_min,H_max) in [(-2020//1000,I"3.66e-16",I"0.0716",I"0.0717"),
                               (-2145//1000,I"1.81e-13",I"0.1293",I"0.1294"),
                               (-2148//1000,I"1.42e-12",I"0.1312",I"0.1313")]
    U = load(joinpath(@__DIR__,"data","U_$(Int(-1000m)).jld2"),"U")
    U = Sequence(cos_space(order(U)),interval.(coefficients(U)))
    r0 = proof_wave(U,m)
    ξ_min,slope_min,Qη_min,H = geometry(U,r0)
    @assert sup(r0) < inf(r0_max) && inf(ξ_min) > sup(I"0.8218")
    @assert inf(slope_min) > 0 && inf(Qη_min) > sup(I"0.0542")
    @assert sup(H_min) < inf(H) && sup(H) < inf(H_max)
    println("m = ",Float64(m),"   ξ_x > ",inf(ξ_min),"   Q-2η > ",inf(Qη_min),"   H/(2π) ∈ ",H)
    waves[m] = (;U,r0)
end


################# Theorem 1.3 (i), for m = -2.020 #################

m = -2020//1000
U,r0 = waves[m]
K0 = 48 ; K1 = 24
a,b = coefficients_irrotational(U,m,r0)

mesh = [1//1000:1//5000:3//1000 ; 4//1000:1//1000:1//100 ; 12//1000:2//1000:1//20 ; 56//1000:6//1000:29//100 ;
        293//1000:3//1000:32//100 ; 1281//4000:1//4000:1306//4000]
branch = continuation_μ(a,b,mesh,0.00007+0.000381im,μ -> min(1//5000,μ/60),K0,K1)
growth = minimum(inf(real_part(D)) for D in branch)
growth_2 = minimum(inf(real_part(D)) for D in branch if 1//20 ≤ D.μ0 && D.μ1 ≤ 29//100)
q = maximum(sup(D.q) for D in branch)
@assert growth > sup(I"5.36e-5") && growth_2 > sup(I"3.27e-3") && q < inf(I"0.681")
println("m = -2.020   ",length(branch)," subintervals   q ≤ ",q,"   Re λ > ",growth,"   Re λ > ",growth_2," for 0.05 ≤ μ ≤ 0.29")

#### Two eigenvalues for 0.3265 ≤ μ ≤ 0.327, in a disk which contains the last one
D = disk(a,b,3265//10000,327//1000,0.12im,1//50,K0,K1;pair=true)
@assert sup(D.q) < inf(I"0.218") && isthinzero(real(D.z[1])) && same_eigenvalues(branch[end],last_center(branch[end]),D,D.z[1])

#### Eigenvalues off the imaginary axis at μ = 0.32665, and on the imaginary axis at μ = 0.32666
D1 = disk(a,b,32665//100000,32665//100000,0.00014+0.11942im,1//50000,K0,K1)
D2 = disk(a,b,32666//100000,32666//100000,0.11955im,1//50000,K0,K1)
D3 = disk(a,b,32666//100000,32666//100000,0.11930im,1//50000,K0,K1)
@assert collision(D,D1,D2,D3)
println("m = -2.020   Collision for some μ ∈ (0.32665,0.32666)   q ≤ ",sup(D.q))


################# Theorem 1.3 (ii), for m = -2.145 #################

m = -2145//1000
U,r0 = waves[m]
K0 = 400 ; K1 = 190
a,b = coefficients_irrotational(U,m,r0)

mesh = [532,534,537,541,548,560,577,604,645,710,810,960,1200,1550,2000,2500,3000,3500,4000,4500,5000]//10000
branch = continuation_μ(a,b,mesh,0.0067-0.0782im,μ -> min(0.005,0.05*sqrt(μ-0.05286)),K0,K1)
growth = minimum(inf(real_part(D)) for D in branch)
growth_2 = minimum(inf(real_part(D)) for D in branch if D.μ0 ≥ 2//5)
q = maximum(sup(D.q) for D in branch)
λ = real_eigenvalue(branch[end],last_center(branch[end]))                # λ(1/2) is real
@assert growth > sup(I"5e-3") && growth_2 > sup(I"0.1246") && q < inf(I"0.816")
@assert sup(I"0.1276") < inf(λ) && sup(λ) < inf(I"0.1377")
println("m = -2.145   ",length(branch)," subintervals   q ≤ ",q,"   Re λ > ",growth,"   Re λ > ",growth_2," for μ ≥ 0.4   λ(1/2) ∈ ",λ)

#### Two eigenvalues for 0.0525 ≤ μ ≤ 0.0532, in a disk which contains the first one
K0 = 500 ; K1 = 250
D = disk(a,b,525//10000,532//10000,-0.0782im,1//45,K0,K1;pair=true)
@assert sup(D.q) < inf(I"0.849") && isthinzero(real(D.z[1])) && same_eigenvalues(branch[1],first_center(branch[1]),D,D.z[1])

#### Eigenvalues on the imaginary axis at μ = 0.0528, and off the imaginary axis at μ = 0.0529
D1 = disk(a,b,529//10000,529//10000,0.0021-0.0782im,1//3000,K0,K1)
D2 = disk(a,b,528//10000,528//10000,-0.0758im,1//3000,K0,K1)
D3 = disk(a,b,528//10000,528//10000,-0.0806im,1//3000,K0,K1)
@assert collision(D,D1,D2,D3)
println("m = -2.145   Collision for some μ ∈ (0.0528,0.0529)   q ≤ ",sup(D.q))


################# Theorem 1.3 (iii), for m = -2.148 #################

m = -2148//1000
U,r0 = waves[m]
K0 = 600 ; K1 = 240
a,b = coefficients_irrotational(U,m,r0)

mesh = [0,7,17,30,48,75,115,160,215,280,350,425,500]//1000
branch = continuation_μ(a,b,mesh,0.1095-0.0035im,μ -> min(0.008,0.004+0.04*μ),K0,K1)
growth = minimum(inf(real_part(D)) for D in branch)
q = maximum(sup(D.q) for D in branch)
λ = real_eigenvalue(branch[1],first_center(branch[1]))                   # λ(0) is real
λ′ = real_eigenvalue(branch[end],last_center(branch[end]))               # λ(1/2) is real
@assert growth > sup(I"0.1049") && q < inf(I"0.84")
@assert sup(I"0.1049") < inf(λ) && sup(λ) < inf(I"0.113") && sup(I"0.1839") < inf(λ′) && sup(λ′) < inf(I"0.2")
println("m = -2.148   ",length(branch)," subintervals   q ≤ ",q,"   Re λ > ",growth,"   λ(0) ∈ ",λ,"   λ(1/2) ∈ ",λ′)
