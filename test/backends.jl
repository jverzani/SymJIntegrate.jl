# how the backends are chosen and combined
@testset "backends" begin
    @syms x a b
    B() = SymJIntegrate.LAST_BACKEND[]
    deriv_ok(F, f; at = 0.7) = abs(N(subs(diff(F, x) - f, x => at))) < 1e-10

    @testset "classification" begin
        rf = SymJIntegrate.risch_first
        @test rf(1 / (x^2 + a), x)                       # rational: Risch
        @test rf((x^3 - 2x + 1) / (x^2 - 1), x)
        @test !rf(x^2 * exp(x), x)                        # not rational: SymJOSR
        @test !rf(sqrt(1 - x^2), x)
        @test !rf(x * sin(x), x)                          # trig: SymJOSR
        @test !rf(atan(x) / x^2, x)
        @test !rf(exp(x) * cosh(x), x)
        @test !SymJIntegrate._isrational(sqrt(x), x)
        @test SymJIntegrate._isrational(sqrt(a) * x^2 / (x - b), x)
    end

    @testset "methods" begin
        @test_throws ArgumentError integrate(x, x; method = :nope)
        # each backend alone
        @test isequal(integrate(x^2, x; method = :risch), x^3 / 3) && B() === :risch
        @test isequal(integrate(x^2, x; method = :osr), x^3 / 3) && B() === :osr
        # :auto: by the classification. Not rational: a quick try of RischIntegrate, SymJOSR,
        # RischIntegrate again; risch_quick = 0: SymJOSR first, as before
        O, J = SymJIntegrate.Options, SymJIntegrate
        if J._risch_has_timeout()
            @test J._order(O(), x * sin(x), x) == (:risch_quick, :osr, :risch)
        end
        @test J._order(O(risch_quick = 0.0), x * sin(x), x) == (:osr, :risch)
        @test J._order(O(), 1 / (x^3 + 1), x) == (:risch, :osr)
        F = integrate(x * sin(x), x)                     # (the quick try, or SymJOSR if it compiles)
        @test B() in (:risch_quick, :osr) && deriv_ok(F, x * sin(x))
        # the quick try's answer is taken only when plain: one expression, no sign of a
        # parameter left open (no cases), no i unless the integrand has one
        @test J._plain(x^2, x, false) && !J._plain(x^2, x, true) && !J._plain(nothing, x, false)
        @test !J._plain(SymJ.IM * x, x, false) && J._plain(SymJ.IM * x, SymJ.IM * x, false)
        if J._risch_has_timeout()
            # cases on the sign of a from RischIntegrate alone; with :auto, SymJOSR's generic answer
            @syms a
            g = exp(x) / (exp(2x) + a)
            @test integrate(g, x; method = :risch, risch_timeout = Inf) isa SymJ.Cases
            G = integrate(g, x; risch_quick = 10.0)
            @test G isa Sym && B() === :osr
        end
        F = integrate(x * sin(x), x; risch_quick = 0)
        @test B() === :osr && deriv_ok(F, x * sin(x))
        F = integrate(x * sin(x), x; risch_quick = 1e-9)  # (out of time at once: SymJOSR)
        @test B() === :osr && deriv_ok(F, x * sin(x))
        F = integrate(1 / (x^3 + 1), x)
        @test B() === :risch && deriv_ok(F, 1 / (x^3 + 1))
        # parameters by cases come from RischIntegrate
        @test integrate(1 / (x^2 + a), x) isa SymJ.Cases
        # :shortest picks the smaller of two answers
        f = sin(x)^3 * cos(x)^2
        F = integrate(f, x; method = :shortest)
        @test deriv_ok(F, f)
        @test SymJIntegrate.leafcount(F) <= SymJIntegrate.leafcount(integrate(f, x; method = :risch))
        # options reach nested integrals (iterated, by pieces)
        @test integrate(x * sin(x), (x, 0, SymJ.PI); method = :risch) == SymJ.PI
        @test integrate(x * sin(x), (x, 0, SymJ.PI); method = :osr) == SymJ.PI
        # definite integrals with :auto: RischIntegrate first, whatever the integrand
        @test integrate(x * sin(x), (x, 0, SymJ.PI)) == SymJ.PI && B() === :risch
    end

    @testset "fallback" begin
        # SymJOSR's own timeout keyword (SymJOSR #39), when it has one: out of time is nothing
        if SymJIntegrate._osr_has_timeout()
            t = @elapsed r = SymJIntegrate._osr(sqrt(tan(x)), x, 1e-3)
            @test r === nothing && t < 1.0
            @test SymJOSR._DEADLINE[] == Inf                 # the session-wide deadline untouched
        end
        # (examples from SymJOSR's notes/risch-comparison, solved by one backend only)
        # SymJOSR with no answer (no time: timeout = 0), RischIntegrate's
        for f in (log(sin(x)) / (sin(x) + 1), 1 / sqrt(csc(x)^2 - 1))
            @test SymJIntegrate._osr(f, x, 0.0) === nothing
            F = integrate(f, x; timeout = 0, risch_timeout = Inf)   # (no limit: CI runners compile slowly)
            @test B() in (:risch, :risch_quick) && deriv_ok(F, f; at = 0.4)
        end
        # RischIntegrate's time limit (RischIntegrate #223), when it has one: none when it
        # goes first, RISCH_FALLBACK_TIMEOUT[] after SymJOSR, risch_timeout to set it
        O = SymJIntegrate.Options
        @test SymJIntegrate._risch_limit(O(), true) == Inf
        @test SymJIntegrate._risch_limit(O(), false) == SymJIntegrate.RISCH_FALLBACK_TIMEOUT[] == 10.0
        @test SymJIntegrate._risch_limit(O(risch_timeout = 2.0), true) == 2.0
        if SymJIntegrate._risch_has_timeout()
            f = x^2 * exp(x)
            @test_throws RischIntegrate.TimedOut integrate(f, x; method = :risch, risch_timeout = 0)
            # RischIntegrate fails (out of time), SymJOSR has an answer
            F = integrate(f, x; method = :risch_osr, risch_timeout = 0)
            @test B() === :osr && deriv_ok(F, f)
            # out of time in both: RischIntegrate's TimedOut, not NotElementary
            @test_throws RischIntegrate.TimedOut integrate(f, x; method = :osr_risch, timeout = 0, risch_timeout = 0)
        end
        # the limits bound a whole integrate call: a backend whose budget for the call is
        # spent (by earlier cases, pieces or antiderivatives) is not called again
        let J = SymJIntegrate, spent(r, o) = J._Budget(r, o)
            J.with(J._OPTS => J.Options(method = :risch, risch_timeout = 5.0), J._BUDGET => spent(5.0, 0.0)) do
                @test_throws (J._risch_has_timeout() ? RischIntegrate.TimedOut : ArgumentError) J._core(x^2, x)
            end
            J.with(J._OPTS => J.Options(method = :osr, timeout = 5.0), J._BUDGET => spent(0.0, 5.0)) do
                @test_throws ArgumentError J._core(x^2, x)
            end
            J.with(J._OPTS => J.Options(method = :osr, timeout = 5.0), J._BUDGET => spent(0.0, 1.0)) do
                @test isequal(J._core(x^2, x), x^3 / 3)        # time left
            end
            # without a limit, no budget is checked
            J.with(J._OPTS => J.Options(method = :risch), J._BUDGET => spent(1e6, 0.0)) do
                @test isequal(J._core(x^2, x), x^3 / 3)
            end
        end
        # nothing from either: RischIntegrate's exception. Without a limit its proof,
        # NotElementary; with the default limit on it as the fallback (10 s, compilation
        # included) it may run out of time first, on a slow machine: TimedOut
        f = exp(exp(x)) / log(x)
        @test_throws RischIntegrate.NotElementary integrate(f, x; risch_timeout = Inf)
        @test_throws (SymJIntegrate._risch_has_timeout() ? Union{RischIntegrate.NotElementary,RischIntegrate.TimedOut} : RischIntegrate.NotElementary) integrate(f, x)
    end

    # domain = :complex (RischIntegrate #226): a local antiderivative in a complex x, with
    # none of the rewrites that take x real (RischIntegrate's handoff note)
    if any(m -> :domain in Base.kwarg_decl(m), methods(RischIntegrate.risch_integrate))
        @testset "domain = :complex" begin
            # F′ = f at points off the real axis, the parameters real
            function cderiv_ok(F, f)
                vals = (a => 0.7, b => -1.3)
                all((0.4 + 0.3im, -1.3 - 0.7im)) do z
                    h = 1e-6
                    d = (N(subs(F, x => z + h, vals...)) - N(subs(F, x => z - h, vals...))) / 2h
                    isapprox(d, N(subs(f, x => z, vals...)); rtol = 1e-6)
                end
            end
            for m in (:risch, :auto)
                @test isequal(integrate(1 / x, x; domain = :complex, method = m), log(x))       # not log|x|
                @test isequal(integrate(1 / (x - a), x; domain = :complex, method = m), log(x - a))
                for f in (1 / (x + 1), 1 / (x - (a + b * im)), 1 / (x - im), exp(im * x), 3 / (x^2 + 1), a / (x - 2))
                    @test cderiv_ok(integrate(f, x; domain = :complex, method = m), f)
                end
            end
            # RischIntegrate 1.7's ComplexIntegralWithRootSums of special-function terms as an
            # expression (casbench bench H: the wrapper failed its check); root sums stay wrapped
            if isdefined(RischIntegrate, :ComplexIntegralWithRootSums)
                for f in (atanh(x) / x, atanh(a * x) / x, log(1 + x) / x, exp(a * x^2))     # real mode's answer, Li₂, erfi
                    F = integrate(f, x; domain = :complex, method = :risch)
                    @test F isa Sym && cderiv_ok(F, f)
                end
                for f in (exp(x) / x, sin(x) / x, cos(x) / x)                                 # Ei, Si, Ci: as in real mode
                    @test isequal(integrate(f, x; domain = :complex, method = :risch), integrate(f, x; method = :risch))
                end
                @test integrate(1 / (x^5 - x + 1), x; domain = :complex, method = :risch) isa RischIntegrate.ComplexIntegralWithRootSums
            end
            # the default is :real; domain = :auto: :complex for an indefinite integral of a
            # holomorphic integrand, :real otherwise
            @test isequal(integrate(1 / x, x), log(abs(x)))
            @test integrate(1 / (x^2 + a), x) isa SymJ.Cases
            @test isequal(integrate(1 / x, x; domain = :auto), log(x))
            @test integrate(1 / (x^2 + a), x; domain = :auto) isa Sym                         # no cases
            @test isequal(integrate(1 / x, x; domain = :auto, method = :risch), log(x))
            @test isequal(integrate(1 / x, (x, 1, 2); domain = :auto), log(Sym(2)))
            let F = integrate(abs(x), x; domain = :auto)
                @test F isa Sym && SymJ._has_fn(F, (:piecewise,))
            end
            SymJIntegrate.with(SymJIntegrate._OPTS => SymJIntegrate.Options(domain = :auto)) do
                @test isequal(integrate(1 / x, x), log(x))
                @test isequal(integrate(1 / x, x; domain = :real), log(abs(x)))
            end
            @test_throws ArgumentError integrate(1 / x, x; domain = :reals)
            # over ℂ, the steps that do not take x real: values the assumptions fix, unknown
            # functions held as integrals, total derivatives; diff of the root-sum wrapper
            let k = Sym(:k), n = Sym(:n), F = SymFunction(:F), t = Sym(:t)
                @test isequal(integrate(exp(k * x), x; assume = (k ~ 0,), domain = :auto), x)
                @test isequal(integrate(x^n, x; assume = (n ~ -1,), domain = :auto), log(x))
                @test isequal(integrate(F(x) + x, x; domain = :auto), x^2 / 2 + SymJ._mkfn_node(:Integral, Sym[F(x), x]))
                @test isequal(integrate(diff(F(2t), t), t; domain = :auto), F(2t))
            end
            let f = (4x - 5) / (x^5 - x + 1)
                @test iszero(SymJ.cancel(diff(integrate(f, x; domain = :auto), x) - f))
            end
            # not holomorphic: passed through, and refused
            for f in (abs(x), sign(x), conj(x))
                @test_throws RischIntegrate.RischNotImplemented integrate(f, x; domain = :complex, method = :risch)
            end
            @test_throws ArgumentError integrate(1 / x, (x, 1, 2); domain = :complex)
        end
    end
end
