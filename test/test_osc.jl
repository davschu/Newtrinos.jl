using LinearAlgebra
using StaticArrays

@testset "Oscillation Physics" begin

    @testset "Configuration" begin
        # Default configuration
        osc = Newtrinos.osc.configure()
        @test osc isa Newtrinos.osc.Osc
        @test osc.cfg isa Newtrinos.osc.OscillationConfig
        @test osc.cfg.flavour isa Newtrinos.osc.ThreeFlavour
        @test osc.cfg.interaction isa Newtrinos.osc.Vacuum
        @test osc.cfg.propagation isa Newtrinos.osc.Basic
        @test osc.cfg.states isa Newtrinos.osc.All

        # Custom configuration
        cfg = Newtrinos.osc.OscillationConfig(
            flavour=Newtrinos.osc.ThreeFlavour(ordering=:IO),
            interaction=Newtrinos.osc.SI(),
            propagation=Newtrinos.osc.Damping(σₑ=0.05),
        )
        osc_io = Newtrinos.osc.configure(cfg)
        @test osc_io.cfg.flavour.ordering == :IO
        @test osc_io.params.Δm²₃₁ < 0  # inverted ordering
    end

    @testset "Parameters and Priors" begin
        # ThreeFlavour NO
        osc = Newtrinos.osc.configure()
        @test haskey(osc.params, :θ₁₂)
        @test haskey(osc.params, :θ₁₃)
        @test haskey(osc.params, :θ₂₃)
        @test haskey(osc.params, :δCP)
        @test haskey(osc.params, :Δm²₂₁)
        @test haskey(osc.params, :Δm²₃₁)
        @test osc.params.Δm²₃₁ > 0  # normal ordering

        # Priors have same keys as params
        @test keys(osc.priors) == keys(osc.params)

        # Sterile has extra parameters
        cfg_sterile = Newtrinos.osc.OscillationConfig(flavour=Newtrinos.osc.Sterile())
        osc_sterile = Newtrinos.osc.configure(cfg_sterile)
        @test haskey(osc_sterile.params, :Δm²₄₁)
        @test haskey(osc_sterile.params, :θ₁₄)
        @test haskey(osc_sterile.params, :θ₂₄)
        @test haskey(osc_sterile.params, :θ₃₄)

        # ADD has extra parameters
        cfg_add = Newtrinos.osc.OscillationConfig(flavour=Newtrinos.osc.ADD())
        osc_add = Newtrinos.osc.configure(cfg_add)
        @test haskey(osc_add.params, :m₀)
        @test haskey(osc_add.params, :ADD_radius)
    end

    @testset "PMNS Matrix" begin
        osc = Newtrinos.osc.configure()
        U = Newtrinos.osc.get_PMNS(osc.params)

        # PMNS should be 3x3
        @test size(U) == (3, 3)

        # PMNS should be unitary: U * U' ≈ I
        @test U * U' ≈ SMatrix{3,3}(I) atol=1e-12

        # U' * U ≈ I
        @test U' * U ≈ SMatrix{3,3}(I) atol=1e-12

        # With zero mixing angles, PMNS should be identity
        zero_params = (θ₁₂=0.0, θ₁₃=0.0, θ₂₃=0.0, δCP=0.0, Δm²₂₁=7.53e-5, Δm²₃₁=2.5e-3)
        U_zero = Newtrinos.osc.get_PMNS(zero_params)
        @test U_zero ≈ SMatrix{3,3}(I) atol=1e-14
    end

    @testset "Matrices function" begin
        osc = Newtrinos.osc.configure()
        U, h = osc.matrices(osc.params)

        # Eigenvalues should be ordered
        @test h[1] == 0.0  # first eigenvalue is zero (baseline subtracted)
        @test h[2] ≈ osc.params.Δm²₂₁
        @test h[3] ≈ osc.params.Δm²₃₁

        # U should still be unitary
        @test U * U' ≈ SMatrix{3,3}(I) atol=1e-12
    end

    @testset "Vacuum Oscillation Probabilities" begin
        osc = Newtrinos.osc.configure()

        E = [1.0, 5.0, 10.0]   # GeV
        L = [1000.0, 5000.0]    # km

        P = osc.osc_prob(E, L, osc.params)
        # P[n_E, n_L, in, out]: P[i,j,α,β] = P(να → νβ)

        @test size(P) == (length(E), length(L), 3, 3)

        # Probability conservation: sum over output flavours = 1
        for i in 1:length(E), j in 1:length(L), k in 1:3
            @test sum(P[i, j, k, :]) ≈ 1.0 atol=1e-10
        end

        # All probabilities should be between 0 and 1
        @test all(P .>= -1e-10)
        @test all(P .<= 1.0 + 1e-10)

        # At L=0, survival probability should be 1 (no oscillation)
        P_zero = osc.osc_prob(E, [0.0], osc.params)
        for i in 1:length(E)
            @test P_zero[i, 1, :, :] ≈ I(3) atol=1e-10
        end

        # With zero mass splittings, no oscillation
        no_osc_params = merge(osc.params, (Δm²₂₁=0.0, Δm²₃₁=0.0))
        P_no_osc = osc.osc_prob(E, L, no_osc_params)
        for i in 1:length(E), j in 1:length(L)
            @test P_no_osc[i, j, :, :] ≈ I(3) atol=1e-10
        end

        # Anti-neutrino probabilities should also conserve probability
        P_anti = osc.osc_prob(E, L, osc.params; anti=true)
        for i in 1:length(E), j in 1:length(L), k in 1:3
            @test sum(P_anti[i, j, k, :]) ≈ 1.0 atol=1e-10
        end
    end

    @testset "Antineutrino Matter Oscillations" begin
        # Test with SI interaction and non-zero δCP to catch double-conjugation bugs
        cfg = Newtrinos.osc.OscillationConfig(interaction=Newtrinos.osc.SI())
        osc = Newtrinos.osc.configure(cfg)
        earth = Newtrinos.earth_layers.configure()
        layers = earth.compute_layers()
        coszen = [-1.0, -0.5, -0.2]
        paths = earth.compute_paths(coszen, layers)

        E = [1.0, 5.0, 10.0]
        params = osc.params

        # Antineutrino probability conservation with matter effects
        P_anti = osc.osc_prob(E, paths, layers, params; anti=true)
        @test size(P_anti) == (length(E), length(coszen), 3, 3)
        for i in 1:length(E), j in 1:length(coszen), k in 1:3
            @test sum(P_anti[i, j, k, :]) ≈ 1.0 atol=1e-10
        end
        @test all(P_anti .>= -1e-10)
        @test all(P_anti .<= 1.0 + 1e-10)

        # Neutrino probability conservation with matter effects
        P_nu = osc.osc_prob(E, paths, layers, params; anti=false)
        for i in 1:length(E), j in 1:length(coszen), k in 1:3
            @test sum(P_nu[i, j, k, :]) ≈ 1.0 atol=1e-10
        end

        # With non-zero δCP, neutrino and antineutrino should differ (CP violation)
        @test !isapprox(P_nu, P_anti, atol=1e-6)
    end

    @testset "NSI Matter Oscillations" begin
        # Exercise the double-conjugation and layer-ordering fix for each NSI
        # interaction model, with complex (non-zero-phase) couplings switched on.
        earth = Newtrinos.earth_layers.configure()
        layers = earth.compute_layers()
        coszen = [-1.0, -0.7, -0.3]
        paths = earth.compute_paths(coszen, layers)
        E = [2.0, 8.0, 20.0]

        nsi_configs = (
            NSI = (cfg=Newtrinos.osc.NSI(), tweak=p -> merge(p, (ε_eμ_re=0.03, ε_eμ_im=0.02, ε_μτ_re=-0.02, ε_μτ_im=0.015))),
            NSI_Standard = (cfg=Newtrinos.osc.NSI_Standard(), tweak=p -> merge(p, (ε_eμ_abs=0.03, δ_eμ=0.7, ε_μτ_abs=0.02, δ_μτ=1.1))),
            NSI_GMP = (cfg=Newtrinos.osc.NSI_GMP(), tweak=p -> merge(p, (ε_1=1.0, ϕ_12=0.1, ϕ_13=0.05, α_1=0.4))),
        )

        for (name, spec) in pairs(nsi_configs)
            cfg = Newtrinos.osc.OscillationConfig(interaction=spec.cfg)
            osc = Newtrinos.osc.configure(cfg)
            params = spec.tweak(osc.params)

            P_nu = osc.osc_prob(E, paths, layers, params; anti=false)
            P_anti = osc.osc_prob(E, paths, layers, params; anti=true)

            @testset "$name" begin
                for i in 1:length(E), j in 1:length(coszen), k in 1:3
                    @test sum(P_nu[i, j, k, :]) ≈ 1.0 atol=1e-8
                    @test sum(P_anti[i, j, k, :]) ≈ 1.0 atol=1e-8
                end
                @test all(P_nu .>= -1e-8) && all(P_nu .<= 1.0 + 1e-8)
                @test all(P_anti .>= -1e-8) && all(P_anti .<= 1.0 + 1e-8)
                # Complex NSI phases should break ν/ν̄ degeneracy
                @test !isapprox(P_nu, P_anti, atol=1e-6)
            end
        end
    end

    @testset "NSI_GMP physics" begin
        # NSI_GMP parametrizes the TOTAL matter potential (SM CC included): H_mat = a·Q U D U† Q†, D = diag(ε_1, ε_2, 0),
        # U = R12(ϕ_12) R13(ϕ_13) R̃23(ϕ_23, δ_NS), Q = diag(e^{iα1}, e^{iα2}, e^{-i(α1+α2)}) (thesis Eq. 5.21); the SM is ε_1 = 1, ϕ = 0.
        # Each check compares oscillation probabilities with an independent implementation of the same physics.
        osc_ = Newtrinos.osc
        earth = Newtrinos.earth_layers.configure()
        layers = earth.compute_layers()
        coszen = [-1.0, -0.7, -0.3]
        paths = earth.compute_paths(coszen, layers)
        E = [2.0, 8.0, 20.0]

        mk(interaction) = osc_.configure(osc_.OscillationConfig(interaction=interaction))
        osc_si, osc_gmp, osc_nsi, osc_fer = mk(osc_.SI()), mk(osc_.NSI_GMP()), mk(osc_.NSI()), mk(osc_.NSI_Fermion())
        probs(o, p) = (o.osc_prob(E, paths, layers, p; anti=false), o.osc_prob(E, paths, layers, p; anti=true))
        maxdiff(a, b) = max(maximum(abs.(a[1] .- b[1])), maximum(abs.(a[2] .- b[2])))
        δcp(p) = merge(p, (δCP=1.0,))   # non-trivial vacuum phase so that the phase conventions matter

        # total potential matrix M = Q U D U† Q† built in the test, with the phase convention of R̃13 in thesis Eq. 2.33
        function total_matrix(; ε_1, ε_2=0.0, ϕ_12, ϕ_13, ϕ_23=0.0, δ_NS=0.0, α_1, α_2)
            R12 = [cos(ϕ_12) sin(ϕ_12) 0; -sin(ϕ_12) cos(ϕ_12) 0; 0 0 1]
            R13 = [cos(ϕ_13) 0 sin(ϕ_13); 0 1 0; -sin(ϕ_13) 0 cos(ϕ_13)]
            R23 = [1 0 0; 0 cos(ϕ_23) sin(ϕ_23)*cis(-δ_NS); 0 -sin(ϕ_23)*cis(δ_NS) cos(ϕ_23)]
            U = R12 * R13 * R23
            Q = Diagonal([cis(α_1), cis(α_2), cis(-(α_1 + α_2))])
            Q * U * Diagonal([ε_1, ε_2, 0.0]) * U' * Q'
        end
        sm = [1.0 0 0; 0 0 0; 0 0 0]
        gp = (ε_1=1.7, ϕ_12=0.37, ϕ_13=-0.21, α_1=0.4, α_2=-0.7)   # generic point, ε_2 = 0
        gp2 = (ε_1=-1.3, ε_2=0.8, ϕ_12=0.5, ϕ_13=0.15, ϕ_23=0.6, δ_NS=0.9, α_1=-0.5, α_2=0.3)   # generic point with ε_2 ≠ 0

        # NSI model parameters (ε = M - diag(1,0,0)) from a total matter potential
        function nsi_params(M)
            ε = M - sm
            merge(δcp(osc_nsi.params), (ε_ee=real(ε[1,1]), ε_μμ=real(ε[2,2]), ε_ττ=real(ε[3,3]),
                ε_eμ_re=real(ε[1,2]), ε_eμ_im=imag(ε[1,2]), ε_eτ_re=real(ε[1,3]), ε_eτ_im=imag(ε[1,3]),
                ε_μτ_re=real(ε[2,3]), ε_μτ_im=imag(ε[2,3])))
        end
        # NSI_Fermion parameters for the same matter potential: M = diag(1,0,0) + f·ε with f = √5 (cosζ + sinζ) at η = 0 (independent of Y_n)
        function fermion_params(M; ζ)
            f = sqrt(5) * (cos(ζ) + sin(ζ))
            ε = (M - sm) / f
            merge(δcp(osc_fer.params), (ε_ee=real(ε[1,1]), ε_μμ=real(ε[2,2]), ε_ττ=real(ε[3,3]),
                ε_eμ_abs=abs(ε[1,2]), δ_eμ=angle(ε[1,2]), ε_eτ_abs=abs(ε[1,3]), δ_eτ=angle(ε[1,3]),
                ε_μτ_abs=abs(ε[2,3]), δ_μτ=angle(ε[2,3]), η_dir=0.0, ζ_dir=ζ))
        end

        @testset "SM limit: ε_1 = 1, ϕ = 0 reproduces SI" begin
            p_gmp = δcp(merge(osc_gmp.params, (ε_1=1.0,)))
            @test maxdiff(probs(osc_gmp, p_gmp), probs(osc_si, δcp(osc_si.params))) < 1e-8
            # ... and the default ε_1 = 0 switches matter effects off completely: the layer Hamiltonian is H_eff itself
            Hv = SMatrix{3,3,ComplexF64}([1.0 0.2+0.1im 0.05; 0.2-0.1im -0.5 0.1im; 0.05 -0.1im 0.3] * 1e-13)
            V, h = osc_.compute_matter_matrices(Hv, 5.0, layers[3], false, osc_.NSI_GMP(), osc_gmp.params)
            @test norm(V * Diagonal(h) * V' - Hv) < 1e-8 * norm(Hv)
        end

        @testset "Eq. 5.22 relations (ε_2 = 0) against NSI" begin
            ε_1, ϕ_12, ϕ_13, α_1, α_2 = gp.ε_1, gp.ϕ_12, gp.ϕ_13, gp.α_1, gp.α_2
            M = total_matrix(; gp...)
            c12, s12, c13, s13 = cos(ϕ_12), sin(ϕ_12), cos(ϕ_13), sin(ϕ_13)
            @test real(M[1,1] - M[2,2]) ≈ ε_1 * (c12^2 - s12^2) * c13^2
            @test real(M[3,3] - M[2,2]) ≈ ε_1 * (s13^2 - s12^2 * c13^2)
            @test M[1,2] ≈ -ε_1 * c12 * s12 * c13^2 * cis(α_1 - α_2)
            @test M[1,3] ≈ -ε_1 * c12 * c13 * s13 * cis(2α_1 + α_2)
            @test M[2,3] ≈ ε_1 * s12 * c13 * s13 * cis(α_1 + 2α_2)
            @test ishermitian(round.(M, digits=12))
            p_gmp = δcp(merge(osc_gmp.params, gp))
            @test maxdiff(probs(osc_gmp, p_gmp), probs(osc_nsi, nsi_params(M))) < 1e-8
        end

        @testset "ϕ_23 and δ_NS drop out for ε_2 = 0" begin
            pa = δcp(merge(osc_gmp.params, gp, (ϕ_23=0.3, δ_NS=0.2)))
            pb = δcp(merge(osc_gmp.params, gp, (ϕ_23=-1.1, δ_NS=2.5)))
            @test maxdiff(probs(osc_gmp, pa), probs(osc_gmp, pb)) < 1e-8
            # with ε_2 ≠ 0 they do matter
            pc = δcp(merge(osc_gmp.params, gp2))
            pd = δcp(merge(osc_gmp.params, gp2, (δ_NS=-0.9,)))
            @test maxdiff(probs(osc_gmp, pc), probs(osc_gmp, pd)) > 1e-6
        end

        @testset "general point (ε_2 ≠ 0, ϕ_23, δ_NS: phase convention of R̃23) against NSI" begin
            M = total_matrix(; gp2...)
            p_gmp = δcp(merge(osc_gmp.params, gp2))
            @test maxdiff(probs(osc_gmp, p_gmp), probs(osc_nsi, nsi_params(M))) < 1e-8
        end

        @testset "NSI_Fermion cross-check (η = 0, so f is independent of Y_n)" begin
            for (name, g) in (("ε_2 = 0", gp), ("ε_2 ≠ 0", gp2)), ζ in (0.0, 0.4)
                M = total_matrix(; g...)
                p_gmp = δcp(merge(osc_gmp.params, g))
                @test maxdiff(probs(osc_gmp, p_gmp), probs(osc_fer, fermion_params(M; ζ=ζ))) < 1e-8
            end
        end

        @testset "NSI_Fermion: no NSI contribution when ε = 0 or f = 0" begin
            P_si = probs(osc_si, δcp(osc_si.params))
            # ε = 0: SI for any direction
            p0 = δcp(merge(osc_fer.params, (η_dir=0.3, ζ_dir=0.2)))
            @test maxdiff(probs(osc_fer, p0), P_si) < 1e-8
            # f = 0 (η = 0, ζ = -π/4: ξ^e + ξ^p = 0) kills the NSI term for any ε and any Y_n
            pf = δcp(merge(osc_fer.params, (η_dir=0.0, ζ_dir=-π/4, ε_ee=0.4, ε_μμ=-0.2, ε_ττ=0.3,
                ε_eμ_abs=0.2, δ_eμ=0.5, ε_eτ_abs=0.3, δ_eτ=-1.0, ε_μτ_abs=0.1, δ_μτ=2.0)))
            @test maxdiff(probs(osc_fer, pf), P_si) < 1e-8
        end

        @testset "SMatrix and AbstractMatrix methods agree" begin
            layer = layers[3]   # layers[1] is the empty outer shell
            p = merge(osc_gmp.params, gp2)
            Hs = zeros(SMatrix{3,3,ComplexF64})
            Hm = zeros(ComplexF64, 3, 3)
            for anti in (false, true)
                Vs, hs = osc_.compute_matter_matrices(Hs, 5.0, layer, anti, osc_.NSI_GMP(), p)
                Vm, hm = osc_.compute_matter_matrices(Hm, 5.0, layer, anti, osc_.NSI_GMP(), p)
                Rs, Rm = Vs * Diagonal(hs) * Vs', Vm * Diagonal(hm) * Vm'
                @test norm(Rs - Rm) < 1e-8 * norm(Rs)
            end
        end
    end

    @testset "CPT symmetry" begin
        osc = Newtrinos.osc.configure()
        E = [2.0, 5.0]
        L = [1000.0]

        P_nu = osc.osc_prob(E, L, osc.params; anti=false)
        P_nubar = osc.osc_prob(E, L, osc.params; anti=true)

        # CPT: P(να→νβ) = P(ν̄β→ν̄α) (transpose of anti)
        for i in 1:length(E), j in 1:length(L)
            @test P_nu[i, j, :, :] ≈ P_nubar[i, j, :, :]' atol=1e-10
        end
    end

    @testset "Select function" begin
        osc = Newtrinos.osc.configure()
        U, h = osc.matrices(osc.params)

        # All selector returns everything unchanged
        U_sel, h_sel, rest = Newtrinos.osc.select(U, h, Newtrinos.osc.All())
        @test U_sel == U
        @test h_sel == h
        @test rest ≈ 0.0

        # Cut with high cutoff returns everything
        U_sel, h_sel, rest = Newtrinos.osc.select(U, h, Newtrinos.osc.Cut(cutoff=1e10))
        @test length(h_sel) == 3
    end

    @testset "Damping propagation" begin
        cfg = Newtrinos.osc.OscillationConfig(propagation=Newtrinos.osc.Damping(σₑ=0.1))
        osc = Newtrinos.osc.configure(cfg)
        E = [1.0, 5.0]
        L = [1000.0]
        P = osc.osc_prob(E, L, osc.params)

        # Probability conservation still holds
        for i in 1:length(E), j in 1:length(L), k in 1:3
            @test sum(P[i, j, k, :]) ≈ 1.0 atol=1e-6
        end

        # All probabilities in valid range
        @test all(P .>= -1e-6)
        @test all(P .<= 1.0 + 1e-6)
    end

    @testset "Decoherent propagation" begin
        cfg = Newtrinos.osc.OscillationConfig(propagation=Newtrinos.osc.Decoherent(σₑ=0.1))
        osc = Newtrinos.osc.configure(cfg)
        E = [1.0, 5.0]
        L = [1000.0]
        P = osc.osc_prob(E, L, osc.params)

        # Probability conservation
        for i in 1:length(E), j in 1:length(L), k in 1:3
            @test sum(P[i, j, k, :]) ≈ 1.0 atol=1e-6
        end

        @test all(P .>= -1e-6)
        @test all(P .<= 1.0 + 1e-6)
    end
end
