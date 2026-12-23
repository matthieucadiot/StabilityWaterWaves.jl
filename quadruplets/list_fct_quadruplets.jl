#### ϵₖ⁻, αₖ in Table 4 and ϵₖ⁺, τₖ in Theorem 7.6
const ϵ⁻ = [I"0.041470",I"0.039920",I"0.039501",I"0.039522",I"0.039747",I"0.040090",I"0.040512",I"0.041000",I"0.041549",
            I"0.042159",I"0.042836",I"0.043588",I"0.044428",I"0.045373",I"0.046448",I"0.047687",I"0.049144",I"0.050901"]
const α = [I"0.128",I"0.237",I"0.278",I"0.357",I"0.426",I"0.486",I"0.538",I"0.581",I"0.615",
           I"0.641",I"0.658",I"0.666",I"0.663",I"0.650",I"0.623",I"0.581",I"0.519",I"0.474"]
const ϵ⁺ = ϵ⁻ .+ I"1e-5"
const τ = [k ≤ 10 ? I"0.00015" : I"0.00006" for k = 1:18]

#### The modes are translated by the integer part of k/2, so that μ becomes k/2
μ_fct(k) = interval(k)/I"2"


#### Disk D on the subinterval between σ0 and σ1, and corresponding values of m
cell(i,σ0,σ1,D) = (;i,σ0,σ1,m = i == 0 ? hull(m̄-σ0^2,m̄-σ1^2) : hull(σ0,σ1),D...)


#### Approximations of λₖ,₁ and λₖ,₂, closest to -5ik/2, where λₖ,₁ = -conj(λₖ,₂) after the collision
function approximate_pair(problem,k)
    n = findall(n -> abs(n[2]) ≤ problem.K1,modes((size(problem.F[1],1)-2)÷4))
    f = mid.(problem.F[1][n,n])
    g = mid.(problem.G[1][n,n])
    λ = -im*eigvals(real(im*(g\f)))
    λ = λ[sortperm(abs.(λ .+ 2.5k*im))[1:2]]
    return iszero(real(λ[1])) ? sort(λ,by=imag,rev=true) : sort(λ,by=real)
end


#### Disks of λₖ,₁ and λₖ,₂ (only λₖ,₂ after the collision), where r, ρ, |s-z₀| depend on the distance d between them
function two_disks(k,σ0,σ1,radii,K0,K1)
    a,b = coefficients_ab(steady_wave(0,σ0,σ1),K0)
    problem = undivided_problem(a,b,μ_fct(k),K1,-2.5k*im)
    λ = approximate_pair(problem,k)
    d = abs(λ[2]-λ[1])
    r,ρ,Δ = radii(d)
    Δ = Δ*(λ[2]-λ[1])/d
    n = iszero(real(λ[1])) ? [1,2] : [2]
    return [cell(0,σ0,σ1,gershgorin(problem,λ[j],interval(r),interval(ρ),interval((-1)^j*Δ))) for j in n],d
end


#### Disks for ϵ between σ0 and σ1. The interval is divided by two if they are too large.
function separate_disks(k,σ0,σ1,r_max,K0,K1)
    function radii(d)
        r = min(r_max,d/6)
        return r,1.5r,min(0.17d,max(0.03,1.6r))
    end
    disks,d = two_disks(k,σ0,σ1,radii,K0,K1)
    if all(D -> sup(D.q) < 0.98 && sup(abs(D.z[2])) < 0.28d,disks)
        return [disks]
    end
    c = (σ0+σ1)/I"2"
    return [separate_disks(k,σ0,c,r_max,K0,K1) ; separate_disks(k,c,σ1,r_max,K0,K1)]
end


#### Disk of the pair (λₖ,₁,λₖ,₂)
function pair_disk(k,σ0,σ1,r,ρ,Δ,K0,K1)
    a,b = coefficients_ab(steady_wave(0,σ0,σ1),K0)
    problem = undivided_problem(a,b,μ_fct(k),K1,-2.5k*im)
    z = im*imag(sum(approximate_pair(problem,k)))/2
    return cell(0,σ0,σ1,gershgorin(problem,z,r,ρ,Δ;pair=true))
end


#### Continuation of a simple eigenvalue λ from σ0 to σ1. The interval is divided by two if a test fails.
function continuation(i,σ0,σ1,λ,μ,radii,K0,K1)
    a,b = coefficients_ab(steady_wave(i,σ0,σ1),K0)
    r,ρ,Δ = radii(i,mid(σ0))
    D = cell(i,σ0,σ1,gershgorin(undivided_problem(a,b,μ,K1,λ),λ,r,ρ,Δ))
    if sup(D.q) < 0.995 && inf(real_part(D)) > 0 && sup(abs(λ-first_center(D))) < 0.95*inf(ρ-r)
        return [D]
    end
    c = (σ0+σ1)/I"2"
    branch = continuation(i,σ0,c,λ,μ,radii,K0,K1)
    return [branch ; continuation(i,c,σ1,mid(last_center(branch[end])),μ,radii,K0,K1)]
end


#### Growth rate at a given ϵ
function growth_at(branch,ϵ)
    D = branch[findfirst(D -> D.i == 0 && sup(D.σ0) ≤ inf(ϵ) && sup(ϵ) ≤ inf(D.σ1),branch)]
    t = (I"2"*ϵ-D.σ0-D.σ1)/(D.σ1-D.σ0)
    return real(D.z[1]+t*D.z[2]) + interval(-1,1)*D.r
end
