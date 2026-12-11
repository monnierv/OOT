module OOTTechnicalNoise

using Random, Statistics, LinearAlgebra

export noise_trace, noise_spectrum, relative_phase, FourierNoise, gaussian_peak, spectral_component, noise_integral

"""One-sided PSD shape. Each component's weight specifies its fraction of the variance."""
function spectral_component(kind; fmin, fmax, modes=128, corner=100., weight=1., modifier=Returns(1.0))
    kind in (:white,:pink,:brownian,:lorentzian,:filtered_pink) ||
        throw(ArgumentError("unknown PSD shape: $kind"))
    isfinite(corner) && corner > 0 || throw(ArgumentError("corner must be positive and finite"))
    shape(f) = (kind === :white ? 1.0 : kind === :pink ? inv(f) :
        kind === :brownian ? inv(f)^2 : kind === :lorentzian ? inv(1+(f/corner)^2) :
        inv(f)/(1+(f/corner)^2)) * modifier(f)
    return (; psd=shape,fmin,fmax,modes,weight)
end

"""A truncated Gaussian vibration band. Width is the standard deviation in Hz."""
function gaussian_peak(frequency, width, weight; modes=8)
    isfinite(width) && width > 0 && frequency > 3width ||
        throw(ArgumentError("peak width must be positive and its band above zero"))
    return (; psd=f->exp(-0.5*((f-frequency)/width)^2),
        fmin=frequency-3width,fmax=frequency+3width,modes,weight)
end

struct FourierNoise
    frequencies::Vector{Float64}
    amplitudes::Vector{Float64}
    phases::Vector{Float64}
    offset::Float64
end

@inline function (noise::FourierNoise)(t::Real)
    x = noise.offset
    @inbounds for i in eachindex(noise.frequencies)
        x += noise.amplitudes[i]*cospi(2noise.frequencies[i]*t+noise.phases[i])
    end
    return x
end

"""Integrate from zero to t, using the same Fourier coefficients as the trace."""
function noise_integral(noise::FourierNoise,t::Real)
    result = noise.offset*t
    @inbounds for i in eachindex(noise.frequencies)
        f = noise.frequencies[i]
        result += noise.amplitudes[i]*sinpi(f*t)*cospi(f*t+noise.phases[i])/(π*f)
    end
    return result
end

"""
    FourierNoise(rng, rms; components=(), lines=(), offset=0.0, sample_rate=Inf)

Each broadband component supplies a callable PSD, band limits, number of modes
and relative variance weight. Lines are (Hz, variance weight). Random stratified
frequencies avoid a shared Fourier repeat period. Phases are uniform and stored
in units of π. Analytical normalization includes all components and lines.
"""
function FourierNoise(rng::AbstractRNG,rms::Real;components=(),lines=(),offset=0.,sample_rate=Inf)
    isfinite(rms) && rms >= 0 && isfinite(offset) && sample_rate > 0 ||
        throw(ArgumentError("invalid RMS, offset or sample rate"))
    frequencies, powers = Float64[], Float64[]
    for c in components
        isfinite(c.weight) && c.weight >= 0 && c.modes isa Integer && c.modes > 0 &&
            0 < c.fmin < c.fmax < min(Inf,sample_rate/2) ||
            throw(ArgumentError("invalid PSD component band, mode count or weight"))
        iszero(c.weight) && continue
        edges = exp.(range(log(c.fmin),log(c.fmax);length=c.modes+1))
        widths = diff(edges)
        f = edges[1:end-1] .+ widths.*rand(rng,c.modes)
        p = c.psd.(f).*widths
        total = sum(p)
        all(x->isfinite(x) && x>=0,p) && isfinite(total) && total>0 ||
            throw(ArgumentError("PSD must have finite, nonnegative power and positive integral"))
        append!(frequencies,f)
        append!(powers,c.weight.*(p./total))
    end
    for (f,weight) in lines
        0<f<min(Inf,sample_rate/2) && isfinite(weight) && weight>=0 ||
            throw(ArgumentError("invalid spectral line"))
        iszero(weight) && continue
        push!(frequencies,f)
        push!(powers,weight)
    end
    total = sum(powers)
    isfinite(total) && (total > 0 || iszero(rms)) ||
        throw(ArgumentError("invalid total spectral power"))
    iszero(rms) && return FourierNoise(Float64[],Float64[],Float64[],Float64(offset))
    return FourierNoise(frequencies,rms.*sqrt.(2 .* (powers./total)),
        2 .* rand(rng,length(frequencies)),Float64(offset))
end

# Provisional spectral shapes and variance weights. RMS budgets live in OOTNoiseStudy.
const VIBRATIONS = (
    gaussian_peak(5.,0.6,.04), gaussian_peak(28.,2.,.08),
    gaussian_peak(60.,0.5,.10), gaussian_peak(120.,0.8,.04),
    gaussian_peak(230.,6.,.09),
)
const DEFAULT_SPECTRA = (
    path=(spectral_component(:pink;fmin=1.,fmax=2000.,weight=.65),VIBRATIONS...),
    eom_phase=(spectral_component(:white;fmin=4.,fmax=2000.),),
    rf_frequency=(spectral_component(:white;fmin=4.,fmax=2000.),),
    power_common=(spectral_component(:white;fmin=1.,fmax=5000.,weight=.5),
                  spectral_component(:pink;fmin=1.,fmax=5000.,weight=.5)),
    power_differential=(spectral_component(:filtered_pink;fmin=1.,fmax=5000.,corner=100.),),
    pointing=(spectral_component(:pink;fmin=1.,fmax=2000.,weight=.65),VIBRATIONS...),
    cooling_frequency=(spectral_component(:white;fmin=4.,fmax=5000.,weight=.7),
                       spectral_component(:pink;fmin=4.,fmax=5000.,weight=.3)),
    auxiliary_frequency=(spectral_component(:white;fmin=1.,fmax=5000.,weight=.5),
                         spectral_component(:pink;fmin=1.,fmax=5000.,weight=.5)),
    polarization=(spectral_component(:pink;fmin=1.,fmax=500.,modes=96),),
)

# Compound-symmetric correlations use a shared contribution plus independent
# innovations. Both are unit variance before the square-root mixing.
function spectral_bank(n,seed,components; common_components=components,ρ=0.,sample_rate=Inf)
    0<=ρ<=1 || throw(ArgumentError("shared variance fraction must lie in [0,1]"))
    rng = Xoshiro(seed)
    shared = FourierNoise(rng,sqrt(ρ);components=common_components,sample_rate)
    individual = [FourierNoise(rng,sqrt(1-ρ);components,sample_rate) for _ in 1:n]
    return [FourierNoise([shared.frequencies; x.frequencies],
        [shared.amplitudes; x.amplitudes],[shared.phases; x.phases],0.) for x in individual]
end

"""
    noise_trace(t; channels=1, rms, fmin, fmax, psd=f->1.0,
                lines=[], drift=nothing, offset=0.0, correlation=I, seed=0)

Synthesize real noise on a uniformly spaced time grid without resampling the
random phases at each step. The offset is separate from the requested AC RMS.
`lines` contains (Hz, RMS) pairs in the same units as `rms`, setting relative
spectral weights before normalization. `drift` optionally gives a deterministic
function of elapsed seconds, also included in the AC RMS budget. The correlation
matrix controls broadband and line innovations between channels. Finite-record
correlations are returned for inspection and can differ from the target.
"""
function noise_trace(t; channels=1, rms, fmin, fmax, psd=f->1.0,
                     lines=Tuple{Float64,Float64}[], drift=nothing,
                     offset=0.0, correlation=I, seed=0)
    n = length(t)
    n >= 3 && channels >= 1 || throw(ArgumentError("need at least three samples and one channel"))
    dt = (last(t)-first(t))/(n-1)
    dt > 0 && all(d->isapprox(d,dt; rtol=1e-8),diff(t)) ||
        throw(ArgumentError("time samples must be uniformly spaced"))
    0 <= fmin <= fmax < 0.5/dt || throw(ArgumentError("invalid frequency band or Nyquist limit"))
    levels = rms isa Real ? fill(rms,channels) : collect(rms)
    offsets = offset isa Real ? fill(offset,channels) : collect(offset)
    length(levels)==length(offsets)==channels && all(x->isfinite(x) && x>=0,levels) &&
        all(isfinite,offsets) || throw(ArgumentError("invalid RMS amplitudes or offsets"))
    C = correlation isa UniformScaling ? Matrix{Float64}(correlation,channels,channels) : Matrix{Float64}(correlation)
    size(C)==(channels,channels) || throw(ArgumentError("wrong correlation matrix size"))
    issymmetric(C) && all(x->isapprox(x,1),diag(C)) ||
        throw(ArgumentError("correlation must be symmetric with unit diagonal"))
    E = eigen(Symmetric(C))
    minimum(E.values) >= -1e-12 || throw(ArgumentError("correlation must be positive semidefinite"))
    mixing = E.vectors * Diagonal(sqrt.(max.(0,E.values)))
    rng = Xoshiro(seed)
    elapsed = t .- first(t)
    df = 1/(n*dt)
    frequencies = Float64[]
    amplitudes = Float64[]
    for bin in max(1,ceil(Int,fmin/df)):floor(Int,fmax/df)
        f = bin*df
        weight = psd(f)
        isfinite(weight) && weight>=0 || throw(ArgumentError("PSD must be nonnegative and finite"))
        iszero(weight) && continue
        push!(frequencies,f)
        push!(amplitudes,sqrt(weight*df))
    end
    for (f,a) in lines
        0<f<0.5/dt && isfinite(a) && a>=0 || throw(ArgumentError("invalid vibration line"))
        push!(frequencies,f)
        push!(amplitudes,a)
    end
    x = zeros(n,channels)
    for (f,a) in zip(frequencies,amplitudes)
        sine = mixing * randn(rng,channels)
        cosine = mixing * randn(rng,channels)
        x .+= a .* (sinpi.(2f.*elapsed) * sine' .+ cospi.(2f.*elapsed) * cosine')
    end
    isnothing(drift) || (x .+= drift.(elapsed))
    all(isfinite,x) || throw(ArgumentError("noise trace must be finite"))
    for i in 1:channels
        y = view(x,:,i)
        y .-= mean(y)
        raw_rms = sqrt(mean(abs2,y))
        if iszero(levels[i])
            fill!(y,0)
        else
            raw_rms > 0 || throw(ArgumentError("no spectral content resolves on this time grid"))
            y .*= levels[i]/raw_rms
        end
    end
    return (; values=x .+ offsets', ac=x, measured_rms=vec(sqrt.(mean(abs2,x;dims=1))),
            measured_correlation=cor(x), frequencies, nominal_bin_width=df)
end

"""One-sided periodogram on the Fourier bins through `fmax`, in signal units²/Hz."""
function noise_spectrum(t, trace; fmax=0.5*(length(t)-1)/(last(t)-first(t)))
    n = length(t)
    size(trace,1)==n || throw(DimensionMismatch("expected one row per time sample"))
    dt = (last(t)-first(t))/(n-1)
    0 < fmax <= 0.5/dt || throw(ArgumentError("spectrum exceeds Nyquist"))
    frequencies = collect(1:min(fld(n,2),floor(Int,fmax*n*dt))) ./ (n*dt)
    psd = zeros(length(frequencies),size(trace,2))
    elapsed = t .- first(t)
    for (i,f) in enumerate(frequencies)
        scale = iseven(n) && i==n÷2 ? dt/n : 2dt/n
        psd[i,:] = scale .* (abs2.(trace' * sinpi.(2f.*elapsed)) .+
                             abs2.(trace' * cospi.(2f.*elapsed)))
    end
    return (; frequencies, psd)
end

"""Pair phase for the convention Φ = (k₁-k₂)⋅r + φ, with Δν = ν₁-ν₂."""
function relative_phase(t, path, frequency_difference, wavelength; offset=0.0)
    length(t)==length(path)==length(frequency_difference) ||
        throw(DimensionMismatch("expected one path and frequency sample per time"))
    cycles = cumsum((frequency_difference[1:end-1] .+ frequency_difference[2:end]) .* diff(t) ./ 2)
    return offset .+ 2π .* (path ./ wavelength .- [0.0; cycles])
end

end
