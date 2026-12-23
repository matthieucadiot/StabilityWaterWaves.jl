#### Here γ = 0 and U = (Q,η₁,η₂,…) in CosFourier. Its norm in X₁ is |Q|+‖η-2‖_X, and the one in X₂ controls η_xx.
const X1 = Ell1(AlgebraicWeight(I"1"))
const X2 = Ell1(AlgebraicWeight(I"2"))
cos_space(K) = CosFourier(K,I"1")

function δ_fct(U)
    δ = copy(U)
    δ[0] = zero(δ[0])
    return δ
end


#### If F(U)ₙ = 0 for n ≥ 1, then (Q-2η)(ξ_x²+η_x²) is constant, and F(U)₀ is its mean minus m²/4
function F_steady(U,m)
    Q4 = U[0]-I"4"
    δ = δ_fct(U) ; δy = Dy(δ)
    J = (I"1"+δy)^2 + differentiate(δ)^2
    F = Q4*δy - δ - δ*δy - Dy(δ^2)/I"2"
    F[0] = Q4*J[0] - I"4"*sum(δ[n]*J[n] for n = 1:order(δ)) - m^2/I"4"
    return F
end


#### The entries of DF(U) for the columns k ≤ K_in and the rows n ≤ K_out
function DF_steady(U,K_in,K_out)
    Q4 = U[0]-I"4"
    δ = δ_fct(U) ; δy = Dy(δ)
    ξx = I"1"+δy ; ηx = differentiate(δ)
    J = ξx^2+ηx^2
    Qη = Q4-I"2"*δ
    v1 = Qη*ξx ; v2 = Qη*ηx
    ω = ω_fct(max(K_in,K_out))
    M(v) = coefficients(project(Multiplication(v),cos_space(K_in),cos_space(K_out)))
    Mδ = M(δ)
    DF = -M(δy) - Mδ*Diagonal(ω[0:K_in]) - Diagonal(ω[0:K_out])*Mδ
    for n = 1:min(K_in,K_out)
        DF[n+1,n+1] += Q4*ω[n]-I"1"
    end
    DF[:,1] .= I"0"
    DF[1,:] .= I"0"
    DF[1,1] = J[0]
    for n = 1:min(K_out,order(δ))
        DF[n+1,1] = δy[n]
    end
    for k = 1:min(K_in,2order(δ))
        DF[1,k+1] = I"4"*(ω[k]*v1[k]-interval(k)*v2[k]-J[k])
    end
    return LinearOperator(cos_space(K_in),cos_space(K_out),DF)
end
ω_fct(K) = Dy(Sequence(cos_space(K),fill(interval(1),K+1)))


#### Newton-Kantorovich argument, where A is given by A_N for n ≤ N and by ((Q-4)D_y)⁻¹ for n > N
function proof_wave(U,m)
    K = order(U) ; N = max(48,ceil(Int,0.24K))
    Q4 = U[0]-I"4" ; δ = δ_fct(U)
    ω = ω_fct(N+2K)
    DF = DF_steady(U,max(2N+K,2K),2N)
    A_N = inv(mid.(coefficients(DF)[:,1:2N+1]))[1:N+1,:]
    A_N = LinearOperator(cos_space(2N),cos_space(N),interval.(A_N))
    norm_A∞ = (I"1"+I"1"/interval(N+1))/Q4                                   # from X₁ to X₂

    ################ Bound Y ######################
    F = setprecision(128) do
        interval.(Float64,F_steady(interval.(BigFloat,U),interval(BigFloat,m)))
    end
    F_tail = Sequence(space(F),[n ≤ N ? I"0" : F[n]/(Q4*ω[n]) for n = 0:2K])
    Y = norm(A_N*project(F,cos_space(2N)),X2) + norm(F_tail,X2)

    ################ Bound Z₁ ######################
    #### Columns k ≤ N, for which DF has finitely many nonzero entries
    B = coefficients(A_N*DF)
    B = interval.(Matrix{Float64}(I,size(B)))-B
    C = coefficients(DF_steady(U,N,N+K))[N+2:end,:]
    C = -Diagonal([I"1"/(Q4*ω[n]) for n = N+1:N+K])*C
    Z1 = opnorm(LinearOperator(cos_space(N),cos_space(N+K),[B[:,1:N+1] ; C]),X2)

    #### Columns k > N, using that 1+|k+l| ≤ (1+|k|)(1+|l|/(N+2)) and ω_{k+l} ≤ ω_k+ω_l
    norm_N(v) = norm(v,1) + norm(differentiate(v),1)/interval(N+2)
    Z1_tail = maximum(norm(Sequence(cos_space(N),B[:,k+1]),X2)/(I"2"*interval(1+k)^2) for k = N+1:size(B,2)-1)
    Z1_tail += norm_A∞*(I"2"*norm_N(δ) + (I"1"+I"2"*norm_N(Dy(δ)))/interval(N+2))
    Z1 = max(Z1,Z1_tail)

    ################ Bound Z₂ on the ball of radius R ######################
    R = I"1e-7"
    norm_DJ = I"2"*(norm(I"1"+Dy(δ),1)+norm(differentiate(δ),1)+I"2"*R)
    norm_D2F = I"3" + I"4"*norm_DJ + I"4"*(abs(Q4)+I"2"*norm(δ,1)+I"3"*R)
    Z2 = (opnorm(A_N,X1,X2)+norm_A∞)*norm_D2F

    r,success = interval_of_existence(Y,Z1,Z2,sup(R))
    @assert success && isguaranteed(r)
    println("K = ",K,"   N = ",N,"   Y = ",sup(Y),"   Z₁ = ",sup(Z1),"   Z₂ = ",sup(Z2),"   r₀ = ",inf(r))
    return interval(inf(r))
end


#### Lower bound on v, using a grid and the error of the linear interpolation
function minimum_fct(v)
    N_fft = 2^17
    d = I"2"*interval(π)/interval(N_fft)
    return interval(minimum(inf,real(fft(v,N_fft)))) - d^2/I"8"*norm(differentiate(v,2),1)
end


#### The function -η_x/sin(x) in CosFourier
function slope(δ)
    p = zero(δ)
    for n = order(δ):-1:1
        p[n-1] = I"2"*interval(n)*δ[n] + (n+1 ≤ order(δ) ? p[n+1] : I"0")
    end
    return p
end


#### Lower bounds on ξ_x, -η_x/sin(x) and Q-2η, and enclosure of H/(2π)
function geometry(U,r0)
    δ = δ_fct(U)
    ξ_min = minimum_fct(I"1"+Dy(δ)) - r0
    slope_min = minimum_fct(slope(δ)) - r0
    Qη_min = U[0]-I"4"-I"2"*δ(I"0") - I"2"*r0
    H = I"4"*sum(δ[n] for n = 1:2:order(U)) + interval(-1,1)*r0
    return ξ_min,slope_min,Qη_min,H/(I"2"*interval(π))
end
