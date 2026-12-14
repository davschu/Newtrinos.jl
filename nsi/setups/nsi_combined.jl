### ANALYSIS SETUP FILE FOR NSI ANALYSIS OF THE SUPER-K ATMOSPHERIC NEUTRINOS DATA SET ###

using Distributions
using DataStructures
using Accessors
using Newtrinos

function setup(; ftype = Float64)

    ### PHYSICS AND EXPERIMENTS ###

    # Spray propagation: sigma_E matched to logE grid for Nyquist (no aliasing),
    # sigma_h = 10 km atmospheric production height uncertainty
    dlogE = 4.0 / 200.0  # logE grid step
    sigma_E = 10.0^dlogE - 1.0  # ~ 0.047, fractional energy smearing
    osc_sk = Newtrinos.osc.configure(
        Newtrinos.osc.OscillationConfig(
            propagation = Newtrinos.osc.Spray(averaging=:gaussian, σ_E=sigma_E, σ_h=10.0), # use Spray propagation (same as in the Super-K configuration)
            interaction = Newtrinos.osc.NSI_Standard(), 
            eigen_method = Newtrinos.BargerEigen() # 3x faster than the default method
        )
    )
    osc_dc = Newtrinos.osc.configure(
        Newtrinos.osc.OscillationConfig(
            propagation = Newtrinos.osc.Basic(), # only basic propagation for DeepCore
            interaction = Newtrinos.osc.NSI_Standard(), 
            eigen_method = Newtrinos.BargerEigen() # 3x faster than the default method
        )
    )

    atm_flux_sk     = Newtrinos.atm_flux.configure(Newtrinos.atm_flux.AtmFluxConfig(nominal_model=Newtrinos.atm_flux.HKKM("kam-ally-20-01-mtn-solmin.d"), systematics_model=Newtrinos.atm_flux.BarrEnergyBands())) # uses kamioka mine flux table
    atm_flux_dc     = Newtrinos.atm_flux.configure(Newtrinos.atm_flux.AtmFluxConfig(nominal_model=Newtrinos.atm_flux.HKKM("spl-nu-20-01-000.d"), systematics_model=Newtrinos.atm_flux.BarrEnergyBands())) # uses south pole flux table
    earth_layers = Newtrinos.earth_layers.configure(Newtrinos.earth_layers.VariableDensity())
    xsec         = Newtrinos.xsec.configure(Newtrinos.xsec.H2O_PCA())
    physics_sk      = (; osc = osc_sk, atm_flux = atm_flux_sk, earth_layers, xsec)
    physics_dc      = (; osc = osc_dc, atm_flux = atm_flux_dc, earth_layers, xsec)
    experiments  = (; deepcore = Newtrinos.deepcore_8y.configure(physics_dc), superk = Newtrinos.super_k.configure(physics_sk))

    p = Newtrinos.get_params(experiments)
    priors = Newtrinos.get_priors(experiments)

    # CP-conserving approximation, fix standard oscillation params that are not relevant to the NSI analysis 
    # fix δCP, θ₁₂, θ₁₃, Δm²₂₁ since we are not sensitive to them with DeepCore
    # fix atm_flux_updown_sigma since it is relevant for enegies below 1 GeV, which is below the DeepCore energy threshold
    # MAYBE also fix atm_flux_nuenuebar_sigma and atm_flux_nuenumu_sigma since they dont really affect the result at the used high energies 
    conditional_vars = Dict(:δCP=>0.0, :θ₁₂=>ftype(33.62 * π/180), :θ₁₃=>ftype(8.54  * π/180), :Δm²₂₁=>ftype(7.40e-5))
    priors = Newtrinos.condition(priors, conditional_vars, p)

    # fix priors of NSI and theta_23 as in icecube paper for 3 year data set 
    @reset priors.θ₂₃   = Uniform(ftype(30*π/180), ftype(60*π/180))
    @reset priors.Δ_eμ     = Uniform(-ftype(5),   ftype(5))
    @reset priors.Δ_τμ     = Uniform(-ftype(0.1), ftype(0.1))
    @reset priors.ε_eμ_abs = Uniform(ftype(0),    ftype(0.3))
    @reset priors.ε_eτ_abs = Uniform(ftype(0),    ftype(0.35))
    @reset priors.ε_μτ_abs = Uniform(ftype(0),    ftype(0.07))
    @reset priors.δ_eμ     = Uniform(ftype(0),    ftype(2π))  
    @reset priors.δ_eτ     = Uniform(ftype(0),    ftype(2π))
    @reset priors.δ_μτ     = Uniform(ftype(0),    ftype(2π))

    # hypotheses: every hypothesis frees the listed NSI parameters and pins all other NSI parameters to 0.

    nsi_names = (:Δ_eμ, :Δ_τμ, :ε_eμ_abs, :ε_eτ_abs, :ε_μτ_abs, :δ_eμ, :δ_eτ, :δ_μτ)

    function nsi_hypothesis(tested)
        pinned = Dict{Symbol, Float64}(k => 0.0 for k in nsi_names if !(k in tested))
        prior = isempty(pinned) ? deepcopy(priors) : Newtrinos.condition(priors, pinned, p)
        (; prior, null = NamedTuple{Tuple(tested)}(ntuple(_ -> 0.0, length(tested))))
    end

    hypotheses = OrderedDict(   # ordered: the scripts list/run hypotheses in this order
        "eμ"    => nsi_hypothesis((:ε_eμ_abs, :δ_eμ)),
        "eτ"    => nsi_hypothesis((:ε_eτ_abs, :δ_eτ)),
        "μτ"    => nsi_hypothesis((:ε_μτ_abs, :δ_μτ)),
        "ee_μμ" => nsi_hypothesis((:Δ_eμ,)),
        "ττ_μμ" => nsi_hypothesis((:Δ_τμ,)),
        "all"   => nsi_hypothesis(nsi_names), # all NSI parameters free
    )

    #return the setup as a named tuple of name, experiments, params, priors, hypotheses
    (; name = "combined_superk_atm+deepcore8y", experiments, params = p, priors, hypotheses)
end
