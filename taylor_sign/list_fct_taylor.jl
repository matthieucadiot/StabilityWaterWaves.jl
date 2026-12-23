#### Partitions into N subintervals of [u0,u1], where u = 2ϵ/ϵ0-1, and of [-(i+1)/10,-i/10]
ϵ_fct(u) = (I"1"+u)/I"2"*ϵ0
partition(u0,u1,N) = [ϵ_fct(u0+(u1-u0)*interval(n)/interval(N)) for n = 0:N]
partition(i,N) = [-interval(i)/I"10"-interval(n)/interval(10N) for n = 0:N]


#### Wb with constant coefficients in the parameter, where a = W/(Q-4-2δ) is given by a geometric series
function Wb_constant(wave,K0)
    (;m,Q,δ,r_Q,r) = wave
    S = Taylor(3)⊗Fourier(K0,I"1")
    δ = ball(δ,r,S;X=ell_X(S))
    r = sequence_error(δ) ; δ = sequence(δ)
    W,ξx,ηx = range_t.(first_derivatives(m,δ,r,S))
    Q4 = range_t(Q)[0] + interval(-1,1)*r_Q - I"4"
    v = I"2"/Q4*range_t(ball(δ,r,S)) ; norm_v = norm(v)
    @assert sup(norm_v) < 0.115
    a = W/Q4
    for n = 1:6
        a = W/Q4 + v*a
    end
    a = ball(sequence(a),sequence_error(a) + norm_v^7/(I"1"-norm_v)*norm(W/Q4),space(a))
    return Wb_fct(a,ξx,ηx)
end


#### Lower bound on v, using |v(x)-v₀| ≤ ‖v-v₀‖₁
function lower_bound(v)
    w = copy(sequence(v))
    w[0] = zero(w[0])
    return inf(real(sequence(v)[0]) - norm(w,1) - sequence_error(v))
end


#### Upper bound on (Wb)(0) and lower bound on Wb on the subintervals of σ
crest(i,σ,K0) = maximum(sup(real(Wb_constant(steady_wave(i,σ[n],σ[n+1]),K0)(I"0"))) for n = 1:length(σ)-1)
surface(i,σ,K0) = minimum(lower_bound(Wb_constant(steady_wave(i,σ[n],σ[n+1]),K0)) for n = 1:length(σ)-1)


#### Upper bound in Remark 8.1, and lower bounds on ξ_x and Q-2η on [0,x₁]
function inclination(i,σ,x1)
    upper = -Inf ; ξ_min = Inf ; Qη_min = Inf
    x = interval(0,sup(x1))
    for n = 1:length(σ)-1
        (;Q,δ,r_Q,r) = steady_wave(i,σ[n],σ[n+1])
        Q,δ = range_t.([Q,δ])
        ξx = ball(I"1"+Dy(δ),r,space(δ))
        ηx = ball(Dx(δ),r,space(δ))
        ξ = real(ξx(x))
        Qη = Q[0] - I"4" - I"2"*real(δ(x)) + interval(-1,1)*(r_Q+I"2"*r)
        ξ_min = min(ξ_min,inf(ξ))
        Qη_min = min(Qη_min,inf(Qη))
        upper = max(upper,sup(atan(real(ηx(x1))/real(ξx(x1))) + x1*interval(sup(ξ))/interval(inf(Qη))))
    end
    return upper,ξ_min,Qη_min
end
