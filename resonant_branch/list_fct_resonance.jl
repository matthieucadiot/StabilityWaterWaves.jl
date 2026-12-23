#### Enclosures of μ_* and λ_* in Lemma 7.1
function resonance()
    μ_star,λ_star = setprecision(256) do
        h = interval(big(2))
        f(μ) = ω₊(interval(18)+μ;h) - ω₋(interval(20)+μ;h)
        μ0 = big(-11526)/100000
        μ1 = big(-11525)/100000
        for i = 1:200
            μ = (μ0+μ1)/2
            mid(f(interval(μ))) < 0 ? μ0 = μ : μ1 = μ
        end
        μ0 -= big(10.0)^(-60) ; μ1 += big(10.0)^(-60)
        @assert sup(f(interval(μ0))) < 0 < inf(f(interval(μ1)))
        μ = interval(μ0,μ1)
        interval(Float64,μ),interval(Float64,-ω₊(interval(18)+μ;h))
    end
    @assert sup(I"-0.11526") < inf(μ_star) && sup(μ_star) < inf(I"-0.11525")
    @assert sup(I"-92.0594") < inf(λ_star) && sup(λ_star) < inf(I"-92.0593")
    return μ_star,ii*λ_star
end


#### a₁, b₁, ā₂, b̄₂ in (7.4) for ϵ between σ0 and σ1, and the errors r_a₂, r_b₂. We divide (5.6) and (5.7) by ϵ and ϵ²,
#### writing η = 2+ϵy, W = A+ϵW₁+ϵ²W₂ and Q-2η = A²+ϵQη₁+ϵ²Qη₂.
function coefficient_expansions(σ0,σ1,K0)
    ϵ = Sequence(Taylor(1),[(σ0+σ1)/I"2",(σ1-σ0)/I"2"])
    U = chebyshev_to_taylor(U_local,I"2"/ϵ0*ϵ-I"1")
    S = Taylor(3)⊗Fourier(K0,I"1")
    ϵ = even_series([ϵ])
    Q2 = even_series([U[1]])
    η1 = even_series([zero(U[3]),U[3]+interval(-1,1)*r_local])
    η2 = even_series([zero(U[4]) ; zero(U[4]) ; U[4:end]])
    r = r_local
    y = η1+ϵ*η2 ; r_y = interval(sup(σ1))*r

    a0 = inv(A) ; b0 = a0^2
    a1 = (I"5"+I"2"*a0)/A^2*η1
    b1 = (a1 + a0*Dy(η1) + real(ii*Th((I"5"+a0)*Dx(η1))) - I"5"*b0*η1)/A

    W2 = I"5"*η2 - I"0.5" + I"5"*(y*Dy(y) - Dy(y^2)/I"2")
    W2 = ball(W2,I"5"*r + I"5"*r_y*(I"3"*norm_X(y)+I"1.5"*r_y),S)
    Qη2 = ball(Q2 - A + ϵ^2/I"4" - I"2"*η2,I"3"*r,S)
    η2x = ball(Dx(η2),r,S) ; η2y = ball(Dy(η2),r,S)
    yx = ball(Dx(y),r_y,S) ; yy = ball(Dy(y),r_y,S)

    ϵ_S,a1_S,b1_S,W1,Qη1 = [ball(v,I"0",S) for v in (ϵ,a1,b1,I"5"*η1,-I"2"*η1)]
    W = ϵ_S*(W1+ϵ_S*W2) + A
    Qη = ϵ_S*(Qη1+ϵ_S*Qη2) + A^2
    a2 = (W2 - a0*Qη2 - a1_S*(Qη1+ϵ_S*Qη2))/Qη
    a12 = a1_S + ϵ_S*a2
    B2 = a2 + a0*η2y + yy*a12 - I"5"*real(yx^2) + real(ii*Th((I"5"+a0)*η2x + (I"5"*yy+a12)*yx))
    b2 = (B2 - b0*W2 - b1_S*(W1+ϵ_S*W2))/W
    return range_t(a1),range_t(b1),range_t(sequence(a2)),range_t(sequence(b2)),sequence_error(a2),sequence_error(b2)
end


#### The divided problem (7.7), with the notations of undivided_problem, λ̄ = 0 and D∞ = F₀. The modes are translated by 19,
#### so that the critical ones are j = ±1, where V_c (resp. L_c) replaces the first column (resp. second row).
function divided_problem(σ0,σ1,K0,K1,μ_star,λ_star)
    a1,b1,a2,b2,r_a2,r_b2 = coefficient_expansions(σ0,σ1,K0)
    ϵ = hull(σ0,σ1)
    a0 = inv(A) ; b0 = a0^2
    a12 = a1+ϵ*a2 ; b12 = b1+ϵ*b2
    a = a0+ϵ*a12
    K = K0+K1 ; μ = I"19"+μ_star
    k = interval.(-K:K) .+ μ
    T = Diagonal(tanh.(I"2"*k))

    #### F-λ_*G = F₀+ϵF₁₂ with F₁₂ = F₁+ϵF₂
    e0 = one(a2)
    F0 = F_mult(a0*e0,b0*e0,T,K) - λ_star*G_mult(a0*e0,T,K) - Diagonal(ii*[k;k])
    F2 = F_mult(a2,b2,T,K) - λ_star*G_mult(a2,T,K)
    F12 = F_mult(a12,b12,T,K) - λ_star*G_mult(a12,T,K)

    #### Kernels of the blocks of F₀ at the critical modes
    R = interval.(Matrix{ComplexF64}(I,2(2K+1),2(2K+1)))
    L = copy(R)
    c1 = K+1 .+ [-1,1] ; c2 = 2K+1 .+ c1
    for (n1,n2) in zip(c1,c2)
        kj = k[n1] ; tj = tanh(I"2"*kj)
        R[n2,n1] = (ii*kj+λ_star*a0)/(λ_star*a0*tj)
        L[n2,n1] = (ii*kj-ii*(I"5"*a0+b0)*tj+λ_star*a0)/(λ_star*a0*tj)
    end

    #### Division by ϵ and ϵ², using (7.5)
    F = L*(F0+ϵ*F12)*R
    LFR = L*F12*R
    F[c2,:] = LFR[c2,:]
    F[:,c1] = LFR[:,c1]
    F[c2,c1] = (L*F2*R)[c2,c1]
    ϵ_LR = fill(ϵ^2,size(F))
    ϵ_LR[c2,:] .= ϵ
    ϵ_LR[:,c1] .= ϵ
    ϵ_LR[c2,c1] .= I"1"
    G = I"512"*(ϵ_LR.*(L*G_mult(a,T,K)*R))

    #### In the tail, the entries of F₀⁻¹ are decreasing in |j+μ-k_*| ≥ d, where k_* = |λ_*|a₀
    abs_λ = abs(λ_star)
    k_star = abs_λ*a0
    d = interval(K1+1)-abs(μ-k_star)
    c0 = I"5"*a0+b0
    A∞ = [d+c0 k_star ; b0 d]/(d^2-c0*d-k_star*b0)
    ϵ = interval(sup(ϵ))
    norm_a12 = norm(a12,1)
    F∞ = ϵ*[abs_λ*norm_a12 abs_λ*norm_a12 ; norm(b12,1) max(norm((I"5"+abs_λ)*a12+b12,1),norm((I"5"-abs_λ)*a12+b12,1))]
    G∞ = I"512"*ϵ^2*norm(a,1)*[I"1" I"1" ; I"0" I"1"]

    #### Errors due to r_a₂, r_b₂, where the third row and column correspond to L_c and V_c
    norm_L = maximum(abs.(L[c2,c1]))
    norm_R = maximum(abs.(R[c2,c1]))
    L = [I"1" I"0" ; I"0" I"1" ; norm_L I"1"]
    R = [I"1" I"0" I"1" ; I"0" I"1" norm_R]
    ϵ_LR = [ϵ^2 ϵ^2 ϵ ; ϵ^2 ϵ^2 ϵ ; ϵ ϵ I"1"]
    E_F = ϵ_LR.*(L*[abs_λ*r_a2 abs_λ*r_a2 ; r_b2 (I"5"+abs_λ)*r_a2+r_b2]*R)
    E_G = I"512"*ϵ_LR.*(L*(ϵ^2*r_a2*[I"1" I"1" ; I"0" I"1"])*R)

    n = modes(K1)
    n1 = findall(n -> n[1]==1,n) ; n2 = findall(n -> n[1]==2,n)
    critical(i) = findall(n -> n[1]==i && abs(n[2])==1,n)
    rows = [n1,setdiff(n2,critical(2)),critical(2)]
    cols = [setdiff(n1,critical(1)),n2,critical(1)]
    return (;F=[F,zero(F)],G=[G,zero(G)],K1,λ̄=zero(ii),A∞,F∞,G∞,E_F,E_G,rows,cols)
end
