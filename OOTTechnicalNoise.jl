module OOTTechnicalNoise

using Random, Statistics, LinearAlgebra

export noise_trace, noise_spectrum, relative_phase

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
