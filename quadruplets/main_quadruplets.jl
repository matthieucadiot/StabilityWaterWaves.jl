include(joinpath(@__DIR__,"..","list_fct.jl"))
include("list_fct_quadruplets.jl")

################# Theorem 7.6. Proposition 7.4 corresponds to k = 2. #################

k_list = 1:18
families = Dict()

for k in k_list
    K0 = 22 ; K1 = 20

    #### (i) Two eigenvalues on the imaginary axis for ϵ ≤ ϵₖ⁻-τₖ, equal to -iω₋(k/2+1) and -iω₊(k/2) at ϵ = 0
    before = separate_disks(k,I"0",ϵ⁻[k]-τ[k],0.06,K0,K1)
    @assert all(isthinzero(real(z)) for (D1,D2) in before for z in [D1.z;D2.z])
    @assert all(sup(imag_part(D2)) < inf(imag_part(D1)) for (D1,D2) in before)
    @assert junctions(first.(before)) && junctions(last.(before))
    D1,D2 = before[1]
    @assert sup(abs(-ii*ω₋(interval(k)/I"2"+I"1")-first_center(D1))) < inf(D1.r)
    @assert sup(abs(-ii*ω₊(interval(k)/I"2")-first_center(D2))) < inf(D2.r)

    #### (ii) Two eigenvalues in the same disk for ϵₖ⁻-τₖ ≤ ϵ ≤ ϵₖ⁺+τₖ
    r,ρ,Δ = k ≤ 10 ? (I"0.2",I"0.25",-ii*I"0.25") : (I"0.28",I"0.31",-ii*I"0.38")
    D = pair_disk(k,ϵ⁻[k]-τ[k],ϵ⁺[k]+τ[k],r,ρ,Δ,K0,K1)
    @assert sup(D.q) < 1 && isthinzero(real(D.z[1])) && isthinzero(D.z[2])

    #### Disjoint disks on the imaginary axis at ϵₖ⁻, and disk with Re λ > 0 at ϵₖ⁺
    D1,D2 = two_disks(k,ϵ⁻[k],ϵ⁻[k],d -> (0.4d,0.45d,0.3d),K0,K1)[1]
    D3 = only(two_disks(k,ϵ⁺[k],ϵ⁺[k],d -> (0.4d,0.45d,0.3d),K0,K1)[1])
    @assert isthinzero(real(D1.z[1])) && isthinzero(real(D2.z[1])) && sup(imag_part(D2)) < inf(imag_part(D1))
    @assert inf(real_part(D3)) > 0
    @assert all(sup(D′.q) < inf(I"0.763") && same_eigenvalues(D′,D′.z[1],D,D.z[1]) for D′ in (D1,D2,D3))

    #### (iii) One eigenvalue with Re λ > 0 for ϵₖ⁺+τₖ ≤ ϵ ≤ 0.055, with smaller radii for k ≤ 2 (Table 3)
    ϵ = [ϵ⁺[k]+τ[k],I"0.055"]
    r_max = [0.06]
    if k == 1
        ϵ = [ϵ[1],I"0.05",I"0.0525",I"0.055"]
        r_max = [0.06,0.0013,0.0013]
    elseif k == 2
        ϵ = [ϵ[1],I"0.043",I"0.044",I"0.04675",I"0.0495",I"0.055"]
        r_max = [0.06,0.0008,0.012,0.012,0.012]
    end
    after = vcat([only.(separate_disks(k,ϵ[n],ϵ[n+1],r_max[n],K0,K1)) for n = 1:length(r_max)]...)
    @assert all(same_eigenvalues(D′,last_center(D′),D,D.z[1]) for D′ in before[end])
    @assert same_eigenvalues(after[1],first_center(after[1]),D,D.z[1])

    #### Continuation up to m = -0.9
    K1 = ceil.(Int,[30,35,39,43,46,50,54,57,60]*(0.55+0.038k))
    K0 = [30,34,36,38,40,42,44,46,48]
    N = [60,22,15,15,15,15,15,15,15]
    if k == 18
        K1[1] = 43 ; K0[1] = 34 ; N[1] = 100
    end
    function radii(i,σ)
        if i == 0 && k == 18
            return 0.145 < σ < 0.169 ? (I"0.02",I"0.024",I"0.04") : (I"0.01",I"0.014",I"0.03")
        elseif i == 0 && k ≤ 2 && σ < 0.1
            return I"0.02",I"0.03",I"0.02"
        end
        return I"0.07",I"0.09",I"0.09"
    end
    for i = 0:8
        σ0,σ1 = i == 0 ? (I"0.055",ϵ0) : (-interval(i)/I"10",-interval(i+1)/I"10")
        σ = [σ0+(σ1-σ0)*interval(n)/interval(N[i+1]) for n = 0:N[i+1]]
        for n = 1:N[i+1]
            append!(after,continuation(i,σ[n],σ[n+1],mid(last_center(after[end])),μ_fct(k),radii,K0[i+1],K1[i+1]))
        end
    end
    @assert junctions(after) && all(inf(real_part(D′)) > 0 for D′ in after)

    #### Bounds in Tables 1 and 4
    growth = minimum(inf(real_part(D′)) for D′ in after if D′.i ≥ 1 || mid(D′.σ0) > 0.0549)
    q = maximum(sup(D′.q) for D′ in after)
    @assert growth > sup(α[k]) && q < inf(I"0.991")
    println("k = ",k,"   ",length(before)," + 1 + ",length(after)," subintervals   q ≤ ",q,"   Re λ > ",growth," for ϵ ≥ 0.055")
    families[k] = (;before=vcat(before...),D,after)
end
@assert !(2 in k_list) || sup(families[2].D.q) < inf(I"0.281")


################# The families of indices k and k+2 are disjoint #################

for k in k_list
    k+2 in k_list || continue
    f = families[k] ; f′ = families[k+2]
    for D in [f.before;f.D;f.after], D′ in [f′.before;f′.D;f′.after]
        @assert isdisjoint_interval(D.m,D′.m) || sup(imag_part(D′)) < inf(imag_part(D))
    end
end


################# Table 3, except the first row #################

for (k,i,N,growth_table,q_table) in [(2,0, 64,I"0.10844",I"0.506"),(2,1,127,I"1.75415",I"0.275"),
                                     (1,0, 62,I"0.11392",I"0.348"),(1,1,127,I"1.04653",I"0.292")]
    k in k_list || continue
    branch = [D for D in families[k].after if (i == 1 ? D.i ≥ 1 : D.i == 0 && mid(D.σ0) > (k == 2 ? 0.0429 : 0.0499))]
    growth = minimum(inf(real_part(D)) for D in branch)
    q = maximum(sup(D.q) for D in branch)
    @assert length(branch) == N && growth > sup(growth_table) && q < inf(q_table)
    println("k = ",k,i == 0 ? "   ϵ ≤ ϵ0" : "   -0.9 ≤ m ≤ -0.1","   ",N," subintervals   q ≤ ",q,"   Re λ > ",growth)
end


################# Corollary 7.7 #################

if 18 in k_list
    g1,g2,g3 = [growth_at(families[18].after,ϵ) for ϵ in (I"0.1",I"0.155",I"0.21")]
    @assert inf(g1) > sup(I"1.48") && sup(g2) < inf(I"0.86") && inf(g3) > sup(I"3.24")
    println("Re λ₁₈,₂ at ϵ = 0.1, 0.155, 0.21 : ",g1," ",g2," ",g3)
end
