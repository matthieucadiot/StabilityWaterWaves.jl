using RadiiPolynomial, IntervalArithmetic, LinearAlgebra, JLD2


################# Laminar flow and steady waves #################

#### Laminar flow at m = m̄ for γ = -5, g = 1, h = 2, and m = m̄-ϵ² with 0 ≤ ϵ ≤ ϵ0 on the local branch
A_fct(h) = I"2.5"*tanh(h) + sqrt((I"2.5"*tanh(h))^2 + tanh(h))
const A = A_fct(I"2")
const m̄ = I"2"*A - I"10"
const ϵ0 = sqrt(m̄ + I"0.1")

ω₊(k;h=I"2") = A_fct(h)*k - I"2.5"*tanh(h*k) + sqrt(k*tanh(h*k) + I"6.25"*tanh(h*k)^2)
ω₋(k;h=I"2") = A_fct(h)*k - I"2.5"*tanh(h*k) - sqrt(k*tanh(h*k) + I"6.25"*tanh(h*k)^2)

const ii = complex(I"0",I"1")


#### Approximations of (Q₂,η₁,η₂) and (Q/25,η) in Theorems 9.2 and 9.3 of [2], and associated radii
const U_local = setprecision(256) do
    load(joinpath(@__DIR__,"data","U_local.jld2"),"V_cheb")
end
const U_main = setprecision(160) do
    [load(joinpath(@__DIR__,"data","U_0$i.jld2"),"U_cheb") for i = 1:9]
end
const r_local = I"1.062e-6"
const r_main = [I"1.61463e-8",I"1.94824e-11",I"7.08388e-13",I"1.52839e-13",I"1.74757e-13",I"4.52290e-13",I"8.57208e-13",I"2.17043e-12",I"2.01339e-11"]


################# Sequences in Fourier or in Taylor⊗Fourier #################

function multiplier(f,v::Sequence)
    T = IntervalArithmetic.numtype(real(eltype(v)))
    return Sequence(space(v),[f(interval(T,α[end]))*v[α] for α in indices(space(v))])
end
multiplier(f,v::InfiniteSequence) = InfiniteSequence(multiplier(f,sequence(v)),sequence_error(v),Ell1())

Dx(v) = multiplier(n -> ii*n,v)
Dy(v) = multiplier(n -> isthinzero(n) ? n+I"0.5" : n*coth(I"2"*n),v)
Th(v) = multiplier(n -> tanh(I"2"*n),v)               # tanh(-2iD_x)


#### The norm of X
ell_X(S) = S isa TensorSpace ? Ell1((IdentityWeight(),AlgebraicWeight(I"1"))) : Ell1(AlgebraicWeight(I"1"))
norm_X(v) = norm(v,ell_X(space(v)))


#### Projection of v on S, where the discarded coefficients are added to the error r
function ball(v::Sequence,r,S;X=Ell1())
    v_tail = copy(v)
    for α in indices(space(v)∩S)
        v_tail[α] = zero(eltype(v))
    end
    return InfiniteSequence(project(v,S),norm(v_tail,X)+r,X)
end
ball(v::InfiniteSequence,S) = ball(sequence(v),sequence_error(v),S)


#### Range of the Fourier coefficients for t ∈ [-1,1]
range_t(v::Sequence) = Sequence(space(v)[2],evaluate(v,(interval(-1,1),nothing))[(0,:)])
range_t(v::InfiniteSequence) = ball(range_t(sequence(v)),sequence_error(v),space(v)[2])


################# Computation of a and b (Section 7.1) #################

#### The polynomials p(u(t)), where p is in the Chebyshev basis and u is affine
function chebyshev_to_taylor(U_cheb,u)
    N = order(space(U_cheb[1]))[1]
    T = [one(u),u]
    for k = 2:N
        push!(T,I"2"*u*T[k]-T[k-1])
    end
    return [sum(interval(Float64,p[(k,0)])*interval(k==0 ? 1 : 2)*T[k+1] for k = 0:N) for p in U_cheb]
end


#### The even function p₀(t) + 2∑ pₙ(t)cos(nx) in Taylor⊗Fourier
function even_series(p)
    N = maximum(order(q) for q in p)
    K = length(p)-1
    v = Sequence(Taylor(N)⊗Fourier(K,I"1"),fill(interval(0),(N+1)*(2K+1)))
    for n = 0:K, l = 0:order(p[n+1])
        v[(l,n)] = p[n+1][l]
        v[(l,-n)] = p[n+1][l]
    end
    return v
end


#### The wave (Q,2+δ) between σ0 (t = -1) and σ1 (t = 1), with errors r_Q on Q and r on δ in X.
#### The parameter is σ = ϵ if i = 0, and σ = m ∈ [-(i+1)/10,-i/10] otherwise.
function steady_wave(i,σ0,σ1)
    σ = Sequence(Taylor(1),[(σ0+σ1)/I"2",(σ1-σ0)/I"2"])
    if i == 0
        U = chebyshev_to_taylor(U_local,I"2"/ϵ0*σ-I"1")
        m = m̄ - σ^2
        Q = I"4" + (A-σ^2/I"2")^2 + σ^2*U[1]                                  # (7.2)
        δ = even_series([zero(σ) ; σ*U[3] ; [σ^2*p for p in U[4:end]]])
        r_Q = interval(sup(σ1))^2*r_local ; r = interval(sup(σ1))*r_local
    else
        U = chebyshev_to_taylor(U_main[i],-I"20"*σ-interval(2i+1))
        m = σ
        Q = I"25"*U[1]
        δ = even_series([zero(σ) ; U[3:end]])
        r_Q = r_main[i] ; r = r_main[i]
    end
    δ = ball(δ,r,Taylor(3)⊗space(δ)[2];X=ell_X(space(δ)))
    return (;m=even_series([m]),Q=even_series([Q]),δ=sequence(δ),r_Q,r=sequence_error(δ))
end


#### W in (5.6), ξ_x and η_x, using ‖D_xv‖₁, ‖D_yv‖₁ ≤ ‖v‖_X
function first_derivatives(m,δ,r,S)
    δy = Dy(δ)
    W = I"5" + m/I"2" + I"5"*δ + I"5"*(δ*δy - Dy(δ^2)/I"2")
    r_W = I"5"*r*(I"1" + I"3"*norm_X(δ) + I"1.5"*r)
    return ball(W,r_W,S),ball(I"1"+δy,r,S),ball(Dx(δ),r,S)
end


#### Wb in (5.7)
Wb_fct(a,ξx,ηx) = ξx*a - I"5"*real(ηx^2) + real(ii*Th((I"5"*ξx+a)*ηx))


#### ā, b̄ of order K₀, affine in t, and r_a, r_b in (7.1)
function coefficients_ab(wave,K0)
    (;m,Q,δ,r_Q,r) = wave
    S = Taylor(3)⊗Fourier(K0,I"1")
    W,ξx,ηx = first_derivatives(m,δ,r,S)
    a = W/ball(Q-I"4"-I"2"*δ,r_Q+I"2"*r,S)
    b = Wb_fct(a,ξx,ηx)/W
    return ball(a,Taylor(1)⊗Fourier(K0,I"1")),ball(b,Taylor(1)⊗Fourier(K0,I"1"))
end


################# Polynomials in t, given by the vector of their coefficients #################

product_t(p,q) = [sum(p[i]*q[n+1-i] for i = max(1,n+1-length(q)):min(n,length(p))) for n = 1:length(p)+length(q)-1]

function minus_zG(F,G,z)
    H = -product_t(z,G)
    for l in eachindex(F)
        H[l] += F[l]
    end
    return H
end

bound_t(p) = sum(abs.(q) for q in p)


################# The eigenvalue problem (5.4) #################

#### The index n = (i,j) is the component i and the Fourier mode j
modes(K) = vec([(i,j) for j = -K:K, i = 1:2])

mult(u,K) = coefficients(project(Multiplication(u),Fourier(K,I"1"),Fourier(K,I"1")))

#### F+[D_x 0 ; 0 D_x] and G for |j| ≤ K, where T is the matrix of tanh(-2iD_x)
function F_mult(a,b,T,K)
    Mₐ = mult(a,K) ; Mᵦ = mult(b,K)
    return [zero(ii*Mₐ) zero(ii*Mₐ) ; -ii*Mᵦ ii*((I"5"*Mₐ+Mᵦ)*T)]
end

function G_mult(a,T,K)
    Mₐ = mult(a,K)
    return [Mₐ -Mₐ*T ; zero(Mₐ) Mₐ]
end


#### F, G and bounds A∞, F∞, G∞ on D∞⁻¹, F-λ̄G-D∞, G for |j| > K₁, where D∞ = -D_x-λ̄ā₀ and λ̄ ≈ λ.
#### E_F, E_G are the errors due to r_a, r_b. The entry (i,k) is a bound from the component k to i.
function undivided_problem(a,b,μ,K1,λ̄)
    r_a = sequence_error(a) ; r_b = sequence_error(b)
    S = space(a)[2] ; K = K1+order(S)
    a = [Sequence(S,a[(l,:)]) for l = 0:1]
    b = [Sequence(S,b[(l,:)]) for l = 0:1]
    k = interval.(-K:K) .+ μ
    T = Diagonal(tanh.(I"2"*k))

    F = [F_mult(a[l],b[l],T,K) for l = 1:2]
    G = [G_mult(a[l],T,K) for l = 1:2]
    F[1] -= Diagonal(ii*[k;k])

    λ̄ = interval(λ̄)
    norm_a = norm(a[1],1)+norm(a[2],1) ; norm_b = norm(b[1],1)+norm(b[2],1)
    norm_5ab = norm(I"5"*a[1]+b[1],1)+norm(I"5"*a[2]+b[2],1)
    d = abs(λ̄)*(norm(a[1]-a[1][0],1)+norm(a[2],1))
    A∞ = [I"1" I"0" ; I"0" I"1"]/(interval(K1+1)-abs(μ+imag(λ̄*a[1][0])))
    F∞ = [d abs(λ̄)*norm_a ; norm_b norm_5ab+d]
    G∞ = norm_a*[I"1" I"1" ; I"0" I"1"]
    E_F = [I"0" I"0" ; r_b I"5"*r_a+r_b]
    E_G = r_a*[I"1" I"1" ; I"0" I"1"]
    groups = [findall(n -> n[1]==i,modes(K1)) for i = 1:2]
    return (;F,G,K1,λ̄,A∞,F∞,G∞,E_F,E_G,rows=groups,cols=groups)
end


################# Enclosure of the Gershgorin disks (Section 6) #################

#### Approximate eigenpair (z₀+tz₁,v₀+tv₁), and left eigenvector ℓ with ℓv₀ = 1
function eigenpair(F,G,z)
    n = size(F[1],1)
    v = ones(ComplexF64,n)
    for i = 1:8
        w = (F[1]-z*G[1])\(G[1]*v)
        z += dot(w,v)/dot(w,w)
        v = w/norm(w,1)
    end
    n0 = argmax(abs.(v))
    e = zeros(ComplexF64,1,n) ; e[n0] = 1/v[n0]
    R = inv([F[1]-z*G[1] -G[1]*v ; e 0])
    w = -R[:,1:n]*((F[2]-z*G[2])*v)
    ℓ = -transpose(R[n+1,1:n])*G[1]
    z = [z,w[n+1]]
    maximum(abs.(real(z))) < 1e-10 && (z = im*imag(z))                 # center on the imaginary axis
    return z,[reshape(v,n,1),reshape(w[1:n],n,1)],reshape(ℓ,1,n),[n0]
end


#### Real basis of the invariant plane of the two eigenvalues closest to z, close to a collision
function invariant_plane(F,G,z)
    n = size(F[1],1)
    H = schur(real.(im*(G[1]\F[1])))
    i = sortperm(abs.(H.values .- im*z))[1:2]
    H = ordschur(H,[j in i for j = 1:n])
    V = H.Z[:,1:2] ; B = H.T[1:2,1:2]
    θ = atan(B[1,1]-B[2,2],-B[1,2]-B[2,1])/2
    V = complex.(V*[cos(θ) -sin(θ) ; sin(θ) cos(θ)])
    R = inv([F[1]-z*G[1] -G[1]*V ; pinv(V) zeros(2,2)])
    ℓ = -R[n+1:n+2,1:n]*G[1]
    return [z,zero(z)],[V,zero(V)],ℓ,qr(real.(transpose(V)),ColumnNorm()).p[1:2]
end


#### Basis and dual basis of the invariant subspace of the N eigenvalues closest to z, after the first p ones
function invariant_subspace(F,G,z,p,N)
    e = eigen(G[1]\F[1])
    i = sortperm(abs.(e.values .- z))[p+1:p+N]
    q = qr(e.vectors[:,i])
    return Matrix(q.Q)[:,1:N],q.R*inv(e.vectors)[i,:]
end


#### Entries giving Zₙ+Yₙ/r̄ₙ in (6.4) with (6.6), where s = z₀+Δ. We use (6.3) if n ∈ 𝓘.
function column_bounds(F,G,P,v,E,z,Δ,𝓘,r,ρ)
    s = [z[1]+Δ,z[2]]
    FP = [X*P for X in F] ; GP = [X*P for X in G]
    H = minus_zG(FP,GP,s) ; H[1] -= E
    B = bound_t(H) + (ρ+abs(Δ))*bound_t(GP)

    Fv = product_t(F,v) ; Gv = product_t(G,v)
    H = minus_zG(Fv,Gv,s) ; H[1] -= E[:,𝓘]
    B[:,𝓘] = bound_t(H) + (I"1"+abs(Δ)/r)*bound_t(minus_zG(Fv,Gv,z))
    return B
end


#### The same for the errors E_F, E_G, where P bounds the two components of the columns of P_K
function error_bounds(E_F,E_G,P,z,Δ,𝓘,r,ρ)
    norm_z = abs(z[1])+abs(z[2])
    norm_s = abs(z[1]+Δ)+abs(z[2])
    r̄_inv = ρ+abs(Δ)                              # 1/r̄ₙ in (6.6) for n ∉ 𝓘
    E = (E_F+(norm_s+r̄_inv)*E_G)*P
    E[:,𝓘] = (E_F+norm_s*E_G+(I"1"+abs(Δ)/r)*(E_F+norm_z*E_G))*P[:,𝓘]
    return E,(E_F+(norm_s+r̄_inv)*E_G)[:,1:2]
end


#### Weighted sums in (6.4), with weights x for |n| ≤ K₁ and x∞ for the tail
function weighted_sums(B,rows,x,x∞)
    xA = transpose(B.A_K)*x ; xA∞ = transpose(B.A∞)*x∞
    norm_A = [maximum(xA[J]) for J in rows]
    norm_A[1:2] = max.(norm_A[1:2],xA∞)
    c = transpose(B.fin)*x + transpose(B.tail)*x∞ + transpose(B.E)*norm_A
    c∞ = [maximum(transpose(H)*x) for H in B.coupling] + transpose(B.tail∞)*x∞ + transpose(B.E∞)*norm_A
    return c,c∞
end


#### Weights given by a power iteration, and computation of q in (6.4)
function column_test(B,rows)
    B_float = map(X -> X isa Vector ? [sup.(Y) for Y in X] : sup.(X),B)
    x = ones(size(B.fin,1)) ; x∞ = ones(2)
    for i = 1:60
        c,c∞ = weighted_sums(B_float,rows,x,x∞)
        c_max = maximum([c;c∞])
        x = c/c_max .+ 1e-7 ; x∞ = c∞/c_max .+ 1e-7
    end
    x = interval.(x) ; x∞ = interval.(x∞)
    c,c∞ = weighted_sums(B,rows,x,x∞)
    q = maximum([c./x;c∞./x∞])
    @assert isguaranteed(q)
    return q
end


#### Proposition 6.3 with s = z₀+Δ. If q < 1, there is one eigenvalue (two if pair = true) in B_r(z₀(t)), and
#### no other one in B_ρ(z₀(t)). N columns of P_K span the approximate invariant subspace of the N next eigenvalues.
function gershgorin(problem,z,r,ρ,Δ;pair=false,N=0)
    (;F,G,K1,λ̄,A∞,F∞,G∞,E_F,E_G,rows,cols) = problem
    @assert all(X -> inf(X) ≥ 0,A∞) && 0 < inf(r) && sup(r) < inf(ρ)
    K = (size(F[1],1)-2)÷4
    n_fin = findall(n -> abs(n[2]) ≤ K1,modes(K))
    n_tail = [findall(n -> n[1]==i && abs(n[2]) > K1,modes(K)) for i = 1:2]

    #### Numerical construction of z₀, P_K and A_K
    f = [mid.(X[n_fin,n_fin]) for X in F] ; g = [mid.(X[n_fin,n_fin]) for X in G]
    z,v,ℓ,𝓘 = pair ? invariant_plane(f,g,z) : eigenpair(f,g,z)
    P_K = I - v[1]*ℓ
    if N > 0
        V,ℓ_V = invariant_subspace(f,g,z[1],length(𝓘),N)
        𝓙 = qr(transpose(V-v[1]*(v[1][𝓘,:]\V[𝓘,:])),ColumnNorm()).p[1:N]
        P_K -= V*ℓ_V
        P_K[:,𝓙] = V
    end
    P_K[:,𝓘] = v[1]
    A_K = inv((f[1]-(z[1]+mid(Δ))*g[1])*P_K)
    z = interval.(z) ; v = [interval.(w) for w in v]
    P_K = interval.(P_K) ; A_K = interval.(A_K)
    s = [z[1]+Δ,z[2]]
    r̄_inv = ρ+abs(Δ)

    #### Rows |j| ≤ K₁
    AF = [A_K*X[n_fin,:] for X in F] ; AG = [A_K*X[n_fin,:] for X in G]
    E = interval.(Matrix{ComplexF64}(I,size(A_K)))
    fin = column_bounds([X[:,n_fin] for X in AF],[X[:,n_fin] for X in AG],P_K,v,E,z,Δ,𝓘,r,ρ)
    H = bound_t(minus_zG(AF,AG,s)) + r̄_inv*bound_t(AG)
    coupling = [H[:,J] for J in n_tail]

    #### Rows |j| > K₁
    O = [zeros(eltype(E),length(J),length(n_fin)) for J in n_tail]
    B = [column_bounds([X[J,n_fin] for X in F],[X[J,n_fin] for X in G],P_K,v,O[i],z,Δ,𝓘,r,ρ) for (i,J) in enumerate(n_tail)]
    tail = A∞*vcat([sum(X,dims=1) for X in B]...)
    tail∞ = A∞*(F∞ + (abs(s[1]-λ̄)+abs(s[2])+r̄_inv)*G∞)

    #### Errors on the coefficients
    P = abs.(P_K) ; P[:,𝓘] = bound_t(v)
    P = vcat([sum(P[J,:],dims=1) for J in cols]...)
    E,E∞ = error_bounds(E_F,E_G,P,z,Δ,𝓘,r,ρ)
    if haskey(problem,:C_F)                       # errors on the entries between |j| ≤ K₁ and |j| > K₁
        C,C∞ = error_bounds(problem.C_F,problem.C_G,P,z,Δ,𝓘,r,ρ)
        tail += A∞*C ; E∞ += C∞
    end

    q = column_test((;A_K=abs.(A_K),A∞,fin,coupling,tail,tail∞,E,E∞),rows)
    return (;z,r,ρ,q)
end


#### (6.7), where z and z′ are the centers of D and D′ at the common endpoint
function same_eigenvalues(D,z,D′,z′)
    d = abs(z-z′)
    return sup(d+D.r) < inf(D′.ρ) || sup(d+D′.r) < inf(D.ρ)
end

first_center(D) = D.z[1]-D.z[2]
last_center(D) = D.z[1]+D.z[2]

function junctions(branch)
    return all(same_eigenvalues(D,last_center(D),D′,first_center(D′)) for (D,D′) in zip(branch[1:end-1],branch[2:end]))
end


#### Enclosures of Re λ and Im λ in the disk
real_part(D) = real(D.z[1]) + interval(-1,1)*(abs(real(D.z[2]))+D.r)
imag_part(D) = imag(D.z[1]) + interval(-1,1)*(abs(imag(D.z[2]))+D.r)
