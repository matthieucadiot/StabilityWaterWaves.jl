#### a = J/W and W²b = ξ_xJ+i tanh(-2iD_x)(Jη_x), where J = ξ_x²+η_x² and W = m/2
function coefficients_irrotational(U,m,r0)
    S = Fourier(order(U),I"1")
    δ = Sequence(S,[n == 0 ? I"0" : U[abs(n)] for n in indices(S)])
    ξx = ball(I"1"+Dy(δ),r0,S)
    ηx = ball(Dx(δ),r0,S)
    W = interval(m)/I"2"
    J = ξx^2 + real(ηx^2)
    return J/W,(ξx*J + real(ii*Th(J*ηx)))/W^2
end


#### The problem (5.4) with γ = 0 and exponents μ+t*dμ, with the notations of undivided_problem and λ̄ = 0.
#### We write tanh(2(j+μ+t*dμ)) = T₀+tT₁+t²T₂, where T₂ encloses the remainder. Since K₀ ≥ 2K₁, the coefficients
#### of order |k| > K₀ only couple |j| ≤ K₁ with |j| > K₁, and are controlled by C_F, C_G.
function irrotational_problem(a,b,μ,dμ,K0,K1)
    @assert K0 ≥ 2K1
    S = Fourier(K0,I"1")
    ā = project(sequence(a),S) ; r_a = sequence_error(a)
    b̄ = project(sequence(b),S) ; r_b = sequence_error(b)

    K = K0+K1
    Mₐ = mult(ā,K) ; Mᵦ = mult(b̄,K) ; O = zero(Mₐ)
    k = interval.(-K:K) .+ μ
    T = tanh.(I"2"*(k .+ dμ*interval(-1,1)))
    T0 = tanh.(I"2"*k)
    T1 = I"2"*dμ*(I"1" .- T0.^2)
    T2 = -I"4"*dμ^2*T.*(I"1" .- T.^2)

    F = [[O O ; O ii*Mᵦ*Diagonal(T)] for T in (T0,T1,T2)]
    F[1] += [O O ; -ii*Mᵦ O] - Diagonal(ii*[k;k])
    F[2] -= Diagonal(fill(ii*dμ,size(F[2],1)))
    G = [[O -Mₐ*Diagonal(T) ; O O] for T in (T0,T1,T2)]
    G[1] += [Mₐ O ; O Mₐ]

    A∞ = [I"1" I"0" ; I"0" I"1"]/(interval(K1+1)-abs(μ)-dμ)
    F∞ = norm(b̄,1)*[I"0" I"0" ; I"1" I"1"]
    G∞ = norm(ā,1)*[I"1" I"1" ; I"0" I"1"]
    E_F = r_b*[I"0" I"0" ; I"1" I"1"]
    E_G = r_a*[I"1" I"1" ; I"0" I"1"]
    C_F = norm(sequence(b)-b̄,1)*[I"0" I"0" ; I"1" I"1"]
    C_G = norm(sequence(a)-ā,1)*[I"1" I"1" ; I"0" I"1"]
    groups = [findall(n -> n[1]==i,modes(K1)) for i = 1:2]
    return (;F,G,K1,λ̄=zero(ii),A∞,F∞,G∞,E_F,E_G,C_F,C_G,rows=groups,cols=groups)
end


#### Disk for the exponents between μ0 and μ1, with ρ = 3r/2 and s-z₀ = r
function disk(a,b,μ0,μ1,λ,r,K0,K1;pair=false)
    μ = interval(Float64,(μ0+μ1)//2)
    dμ = interval(Float64,(μ1-μ0)//2)
    r = interval(Float64,r)
    problem = irrotational_problem(a,b,μ,dμ,K0,K1)
    return (;μ0,μ1,gershgorin(problem,λ,r,I"1.5"*r,r;pair,N=8)...)
end


#### Continuation of a simple eigenvalue λ on the subintervals of mesh, with radii r_fct(μ)
function continuation_μ(a,b,mesh,λ,r_fct,K0,K1)
    branch = []
    for n = 1:length(mesh)-1
        push!(branch,disk(a,b,mesh[n],mesh[n+1],λ,r_fct(mesh[n]),K0,K1))
        λ = mid(last_center(branch[end]))
    end
    @assert junctions(branch)
    @assert all(sup(D.q) < 1 && inf(real_part(D)) > 0 for D in branch)
    return branch
end


#### Collision of the two eigenvalues in D, which are on the imaginary axis (disks D2, D3) for one value of μ,
#### and off the imaginary axis (disk D1 and its reflection) for another one
function collision(D,D1,D2,D3)
    contained = all(sup(D′.q) < 1 && same_eigenvalues(D′,D′.z[1],D,D.z[1]) for D′ in (D1,D2,D3))
    imaginary = isthinzero(real(D2.z[1])) && isthinzero(real(D3.z[1])) && sup(imag_part(D3)) < inf(imag_part(D2))
    return contained && imaginary && inf(real_part(D1)) > 0
end


#### The eigenvalue is real for μ = 0 and μ = 1/2 if B_ρ(λ) contains the reflection of B_r(λ) about the real axis
function real_eigenvalue(D,λ)
    @assert sup(abs(λ-conj(λ))+D.r) < inf(D.ρ)
    return real(λ)+interval(-1,1)*D.r
end
