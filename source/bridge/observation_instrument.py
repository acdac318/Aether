"""Classical instrument readout for independent delay, wavelength and time-of-flight bins."""
import math
from itertools import chain

import numpy as np
from scipy.constants import Avogadro, atomic_mass, elementary_charge
from scipy.special import erf, ndtr


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _numeric(x, name):
    v = np.asarray(x)
    _check(v.dtype.kind in "iuf" and np.isfinite(v).all(), "Invalid " + name)
    return v.astype(float, copy=False)


def _scalar(x, name, lo=None, hi=None):
    v = _numeric(x, name)
    _check(v.ndim == 0 and (lo is None or lo <= v) and (hi is None or v <= hi), "Invalid " + name)
    return float(v)


def _positive(x, name):
    value = _scalar(x, name)
    _check(value > 0, "Positive " + name + " required.")
    return value


def _vector(x, name, n=None, lo=None, hi=None):
    v = _numeric(x, name)
    if n is not None and v.ndim == 0:
        v = np.full(n, float(v))
    _check(v.ndim == 1 and len(v) and (n is None or len(v) == n) and
           (lo is None or v.min() >= lo) and (hi is None or v.max() <= hi), "Invalid " + name)
    return v


def _axis(x):
    v = _vector(x, "axis")
    _check((np.diff(v) > 0).all(), "Axis must be strictly increasing.")
    return v


def _edges(x):
    _check(len(x) > 1, "At least two samples required for the response.")
    mid = x[:-1] + np.diff(x)/2
    return np.r_[2*x[0]-mid[0], mid, 2*x[-1]-mid[-1]]


def _intervals(z):
    """Standard normal mass of successive ordered bins, even in the right tail."""
    # Difference survival probabilities on the right. Subtracting from 1
    # before differencing can lose a weak peak entirely.
    left, right = z[:-1], z[1:]
    mass = np.abs(np.diff(ndtr(-np.abs(z))))
    central = ((left <= 0) & (right >= 0)) | ((left > -.5) & (right < .5))
    if np.any(central):
        root = math.sqrt(2)
        mass[central] = .5*(erf(right[central]/root)-erf(left[central]/root))
    return mass


def _regular_blur(x, y, sigma, boundary, bounds, lows, highs):
    """Exact translation of the Gaussian stencil with separate end bins."""
    n = len(x)
    step = x[1]-x[0]
    if (boundary not in ("hold", "causal") or (boundary=="causal" and x[0]!=0)
            or not np.all(np.diff(x)==step)
            or not np.all(bounds[1:-1]-x[:-1]==.5*step)
            or not np.all(x[1:]-bounds[1:-1]==.5*step)):
        return None
    # Use the actual searchsorted windows, including exact eight-sigma ties.
    rows = np.arange(n)
    left = int(np.max(rows-lows))
    right = int(np.max(highs-rows-1))
    if (not np.array_equal(lows,np.maximum(rows-left,0)) or
            not np.array_equal(highs,np.minimum(rows+right+1,n))):
        return None
    offsets = np.arange(-left,right+2,dtype=float)-.5
    kernel = _intervals(offsets*step/sigma)
    # Direct linear correlation preserves nonnegative intensities. No FFT
    # wraparound, extrapolation or subtraction of two large endpoint terms.
    interior = y.copy()
    interior[0] = interior[-1] = 0.
    result = np.correlate(interior,kernel,"full")[right:right+n]
    t = x[:left+1]
    if boundary=="hold":
        first = ndtr((bounds[1]-t)/sigma)
    else:
        # Each delay j sees the first bin in [-j, 1/2-j] grid steps.
        # Integrate alternating half-steps in ascending order then reverse.
        first = _intervals((np.arange(2*left+2,dtype=float)*.5-left)*step/sigma)[::2][::-1]
    result[:left+1] += first*y[0]
    result[-right-1:] += ndtr((x[-right-1:]-bounds[-2])/sigma)*y[-1]
    return result


def _blur(x, y, fwhm, boundary):
    """Gaussian response of a piecewise constant trace, including unequal time steps."""
    if fwhm == 0:
        return y.copy()
    sigma = fwhm/math.sqrt(8*math.log(2))
    bounds = _edges(x)
    if boundary == "hold":
        bounds[0], bounds[-1] = -np.inf, np.inf
    elif boundary == "causal":
        bounds[0] = max(0., bounds[0])
        bounds[-1] = np.inf
    # Keep only neighbouring bins through eight sigma. Never construct an n*n matrix.
    result = np.empty(len(x))
    lows = np.maximum(0, bounds.searchsorted(x-8*sigma)-1)
    highs = np.minimum(len(x), bounds.searchsorted(x+8*sigma))
    if len(x)>=16:
        regular = _regular_blur(x, y, sigma, boundary, bounds, lows, highs)
        if regular is not None:
            return regular
    # Evaluate the CDF in bounded blocks, retaining the original integration
    # bounds and the same per-row dot product even on irregular delay grids.
    # Clipping the padded tail to b gives exactly zero extra weight.
    max_width = int(np.max(highs-lows))
    block = min(512,max(1,65536//(1+max_width)))
    if block==1 or len(x)<16:
        for j,(a,b) in enumerate(zip(lows,highs)):
            result[j] = np.dot(_intervals((bounds[a:b+1]-x[j])/sigma), y[a:b])
        return result
    for start in range(0,len(x),block):
        stop = min(start+block,len(x))
        lo,hi = lows[start:stop],highs[start:stop]
        width = int(np.max(hi-lo))
        idx = np.minimum(lo[:,None]+np.arange(width+1),hi[:,None])
        values = bounds[idx]
        values -= x[start:stop,None]
        values /= sigma
        ndtr(values,out=values)
        weight = np.diff(values,axis=1)
        for j,(a,b) in enumerate(zip(lo,hi)):
            result[start+j] = np.dot(weight[j,:b-a], y[a:b])
    return result


def _trace(source):
    rows = source.get("trace")
    _check(isinstance(rows, list) and rows and all(isinstance(r, dict) for r in rows), "Supply a time trace.")
    return _axis([r.get("timeFs", r.get("time")) for r in rows]), rows


def _pop(rows):
    v = _numeric([r.get("states", r.get("populations")) for r in rows], "state populations")
    _check(v.ndim == 2 and v.shape[1] > 0 and v.min() >= 0 and v.sum(axis=1).max() <= 1+1e-8,
           "Invalid state populations.")
    return v


def _count(q, source):
    return _scalar(q.get("molecules", source.get("photons")), "initial molecule count", 0)


def _column(q):
    # mol L^-1 * molecules mol^-1 / (1000 cm^3 L^-1) * path in cm
    return _scalar(q.get("concentrationM"), "concentrationM", 0)*Avogadro/1000*_positive(q.get("pathCm"), "pathCm")


def _emission(q, source, kind, warnings):
    x, rows = _trace(source)
    count = _count(q, source)
    if kind == "fluorescence":
        p = _pop(rows)
        rates = _vector(q.get("radiativeRatesPerS"), "radiativeRatesPerS", p.shape[1], 0)
        gate = _positive(q.get("gateFs"), "gateFs")*1e-15
        warnings.append("Short-gate rates assume the supplied populations already include radiative loss.")
        if rates.max()*gate > .05:
            warnings.append("Shorten the gate or integrate the time-dependent emission rate explicitly.")
        return x, (p @ rates)*(count*gate)
    detector = q.get("detector")
    _check(isinstance(detector, str) and detector, "LIF requires a named detection window.")
    occupation = _vector([r.get("detectors", {}).get(detector) for r in rows],
                         "detection window expectation", len(x), 0, 1+1e-8)
    excitation = _scalar(q.get("excitationProbability"), "excitationProbability", 0, 1)
    fluorescence = _scalar(q.get("fluorescenceYield"), "fluorescenceYield", 0, 1)
    warnings.append("LIF assumes independent probe delays and incoherent fluorescence integrated after each probe.")
    return x, count*excitation*fluorescence*occupation


def _absorption(q, source, kind, width):
    if kind == "absorbance":
        if "rows" in source:
            _check("wavelengthsNm" not in q, "Choose one source of wavelengths.")
            x = _axis([row["nm"] for row in source["rows"]])
        else:
            x = _axis(q["wavelengthsNm"])
        _check(x.min() > 0, "Positive wavelengths required.")
        if "crossSectionCm2" in q:
            optical = _vector(q["crossSectionCm2"], "crossSectionCm2", len(x), 0)*_column(q)/math.log(10)
        else:
            _check("concentrationM" not in q and "pathCm" not in q,
                   "Apply concentration and path length when computing the absorbed fraction.")
            absorbed = _vector([row["absorbedFraction"] for row in source["rows"]],
                               "absorbed fraction", len(x), 0, 1)
            _check(absorbed.max() < 1., "Absorbed fraction of one gives only a lower bound.")
            optical = -np.log1p(-absorbed)/math.log(10)
        blank = np.zeros(len(x))
        unit = "nm"
    else:
        unit = "fs"
        if "deltaCrossSectionCm2" in q:
            _check("timesFs" not in q, "The population trace supplies its own time axis.")
            x, rows = _trace(source)
            p = _pop(rows)
            delta = _vector(q["deltaCrossSectionCm2"], "deltaCrossSectionCm2", p.shape[1])
            optical = (p @ delta)*_column(q)/math.log(10)
        else:
            _check("concentrationM" not in q and "pathCm" not in q,
                   "Use the supplied deltaAbsorbance directly, without rescaling.")
            x = _axis(q["timesFs"])
            optical = _vector(q["deltaAbsorbance"], "deltaAbsorbance", len(x))
        blank = _vector(q.get("offAbsorbance"), "offAbsorbance", len(x), 0)
    incident = _vector(q["incidentPhotons"], "incidentPhotons", len(x), 0)
    _check(incident.min() > 0 and (blank+optical).min() >= -1e-12,
           "Positive reference required. A net amplifying medium needs a gain model.")
    off = incident*10**(-blank)
    on = incident*10**(-blank-optical)
    # Convolve photon intensities, never absorbances. Before the pump, the
    # probe sees the unexcited sample, so only the difference has causal support.
    ref = _blur(x, off, width, "hold")
    causal = kind == "transientAbsorption" and x[0] == 0 and width
    # Weak signals can be smaller than a single count's floating-point
    # spacing. Keep their intensity difference through the detector response.
    relative = None
    if width and np.max(np.abs(optical)) <= .25:
        difference = off*np.expm1(-math.log(10)*optical)
        delta = _blur(x, difference, width, "causal" if causal else "hold")
        relative = np.divide(delta,ref,out=np.zeros_like(ref),where=ref>0)
        signal = ref+delta
    elif causal:
        # Integrate both positive contributions explicitly. Subtracting the
        # full pump-off baseline can erase a weak transmitted signal.
        sigma = width/math.sqrt(8*math.log(2))
        signal = _blur(x, on, width, "causal")
        first = x-8*sigma <= x[1]*.5
        signal[first] += off[0]*ndtr(-x[first]/sigma)
    else:
        signal = _blur(x, on, width, "hold")
    return x, unit, optical, signal, ref, relative


def _tof(q, source, width, warnings):
    x = _axis(q["timesNs"])
    bounds = _edges(x)
    length = _positive(q["flightM"], "flightM")
    voltage = _positive(q["voltageV"], "voltageV")
    delay = _scalar(q.get("delayNs", 0), "delayNs")
    ns = 1e9*length*math.sqrt(atomic_mass/(2*voltage*elementary_charge))
    sigma = width/math.sqrt(8*math.log(2))
    total, peaks = 0., []
    ideal, signal = np.zeros(len(x)), np.zeros(len(x))
    ions = q["ions"]
    _check(isinstance(ions, list) and ions, "Supply at least one ion.")
    for ion in ions:
        mass = _positive(ion["massU"], "massU")
        z = _positive(ion["charge"], "absolute charge number")
        _check(z.is_integer(), "Use a positive integer charge magnitude.")
        if "product" in ion:
            _check("count" not in ion, "Choose explicit count or product yield.")
            y = _scalar(source["products"][ion["product"]], "product yield", 0)
            count = _count(q, source)*y*_scalar(ion["ionization"], "ionization", 0, 1)
        else:
            count = _scalar(ion["count"], "ion count", 0)
        time = delay + ns*math.sqrt(mass/z)
        k = bounds.searchsorted(time, side="right")-1
        if 0 <= k < len(x):
            ideal[k] += count
        if width and count:
            # Beyond 40 sigma the Gaussian CDF tail is zero in binary64.
            # Retain both crossing bins, including on arbitrary time axes.
            a = max(0,bounds.searchsorted(time-40*sigma)-1)
            b = min(len(x),bounds.searchsorted(time+40*sigma,side="right"))
            if b>a:
                signal[a:b] += count*_intervals((bounds[a:b+1]-time)/sigma)
        total += count
        peaks.append(dict(massOverCharge=mass/z, timeNs=time, ions=count))
    if not width:
        signal = ideal.copy()
    if signal.sum() < total*(1-1e-9):
        warnings.append("The flight-time acquisition window excludes part of the ion signal.")
    return x, ideal, signal, peaks, [((v-delay)/ns)**2 if v > delay else None for v in x]


def _detector(i, n):
    _check(isinstance(i, dict) and set(i) <= {"efficiency", "gain", "offset", "background", "readNoise",
           "saturation", "shotNoise", "seed", "fwhm", "axisScale", "axisOffset"},
           "Unknown instrument setting.")
    _check(type(i.get("shotNoise", False)) is bool, "Use a Boolean for shotNoise.")
    seed = i.get("seed", 0)
    _check(type(seed) is int and 0 <= seed < 2**64, "Use an unsigned 64-bit seed.")
    rng = np.random.default_rng(seed)
    efficiency = _vector(i.get("efficiency", 1), "efficiency", n, 0, 1)
    gain = _positive(i.get("gain", 1), "gain")
    zero = _scalar(i.get("offset", 0), "offset")
    dark = _vector(i.get("background", 0), "background", n, 0)
    read = _scalar(i.get("readNoise", 0), "readNoise", 0)
    full = _positive(i["saturation"], "saturation") if "saturation" in i else None

    def detect(signal=None, raw=None):
        expected = std = None
        if signal is not None:
            _check(signal.min() >= 0 and np.isfinite(signal).all(), "Invalid signal.")
            detected = efficiency*signal+dark
            expected = zero+gain*detected
            shot = i.get("shotNoise", False)
            raw = zero+gain*(rng.poisson(detected) if shot else detected)
            if read:
                raw = raw+rng.normal(0, read, n)
            std = np.sqrt((gain**2*detected if shot else np.zeros(n))+read**2)
        else:
            raw = _vector(raw, "counts", n)
        saturated = raw >= full if full is not None else np.zeros(n, bool)
        if full is not None:
            raw = np.minimum(full, raw)
        corrected = np.full(n, np.nan)
        np.divide((raw-zero)/gain-dark, efficiency, out=corrected, where=(~saturated) & (efficiency > 0))
        # Convert numeric columns once instead of indexing NumPy per bin.
        calibrated = (v if math.isfinite(v) else None for v in corrected.tolist())
        columns = zip(raw.tolist(), saturated.tolist(), calibrated)
        if signal is None:
            return [dict(counts=a, saturated=b, calibrated=c) for a,b,c in columns]
        return [dict(counts=a, saturated=b, calibrated=c, expectedCounts=e, noiseStd=s)
                for (a,b,c),e,s in zip(columns,expected.tolist(),std.tolist())]

    return detect


_KEYS = {
    "fluorescence": {"molecules", "radiativeRatesPerS", "gateFs"},
    "lif": {"molecules", "detector", "excitationProbability", "fluorescenceYield"},
    "spectrum": {"wavelengthsNm", "photons"},
    "absorbance": {"wavelengthsNm", "incidentPhotons", "crossSectionCm2", "concentrationM", "pathCm"},
    "transientAbsorption": {"timesFs", "incidentPhotons", "offAbsorbance", "deltaAbsorbance",
                            "deltaCrossSectionCm2", "concentrationM", "pathCm"},
    "tof": {"molecules", "ions", "timesNs", "flightM", "voltageV", "delayNs"},
    "calibrate": {"rawAxis", "axisUnit", "counts", "referenceCounts"},
}


def calculate(request):
    """Evaluate an ideal signal and the corresponding synthetic detector output.

    Input conventions, the response boundary policy and inverse-calibration
    limits are specified in docs/observation-instrument.md.
    """
    _check(isinstance(request, dict), "Expected an instrument request.")
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            return _calculate(request)
    except (KeyError, TypeError, AttributeError, IndexError, OverflowError, FloatingPointError):
        raise ValueError("Missing or invalid instrument inputs. Check the signal type, units and array lengths.") from None


def _log_ratio(blank, value):
    if abs(blank-value)<.5*value:
        return math.log1p((blank-value)/value)/math.log(10)
    return math.log10(blank)-math.log10(value)


def _calculate(q):
    kind = q["kind"]
    _check(isinstance(kind, str) and kind in _KEYS, "Unknown instrument signal.")
    _check(set(q) <= _KEYS[kind] | {"kind", "instrument", "source"}, "Unexpected signal parameter.")
    if kind == "transientAbsorption":
        _check(("deltaAbsorbance" in q) != ("deltaCrossSectionCm2" in q),
               "Choose either tabulated deltaAbsorbance or state cross sections.")
    source = q.get("source", {})
    i = q.get("instrument", {})
    width = _scalar(i.get("fwhm", 0), "fwhm", 0)
    scale = _positive(i.get("axisScale", 1), "axisScale")
    offset = _scalar(i.get("axisOffset", 0), "axisOffset")
    warnings, extra = [], {}
    ref = masses = reference = None
    if kind == "calibrate":
        raw_axis = _axis(q["rawAxis"])
        x = (raw_axis-offset)/scale
        unit = q["axisUnit"]
        _check(isinstance(unit, str) and unit, "Specify axisUnit.")
        if "counts" not in q:
            raise ValueError("Missing counts.")
        _vector(q["counts"], "counts", len(x))
        ideal = signal = None
    else:
        if kind in ("fluorescence", "lif"):
            unit = "fs"
            x, ideal = _emission(q, source, kind, warnings)
            signal = _blur(x, ideal, width, "causal" if x[0] == 0 else "hold")
        elif kind == "spectrum":
            unit = "nm"
            x = _axis(q["wavelengthsNm"])
            _check(x.min() > 0, "Positive wavelengths required.")
            ideal = _vector(q["photons"], "photons", len(x), 0)
            signal = _blur(x, ideal, width, "hold")
        elif kind in ("absorbance", "transientAbsorption"):
            x, unit, ideal, signal, ref, relative = _absorption(q, source, kind, width)
        else:
            unit = "ns"
            x, ideal, signal, extra["peaks"], masses = _tof(q, source, width, warnings)
        raw_axis = x*scale+offset

    detect = _detector(i, len(x))
    measured = detect(signal, q.get("counts"))
    if ref is not None or "referenceCounts" in q:
        reference = detect(ref, q.get("referenceCounts"))
    rows = []
    for j, reading in enumerate(measured):
        row = dict(x=float(x[j]), rawX=float(raw_axis[j]), **reading)
        if masses is not None:
            row["massOverCharge"] = masses[j]
        if ideal is not None:
            row["ideal"] = float(ideal[j])
        value = row["calibrated"]
        if reference is not None:
            blank = reference[j]["calibrated"]
            row.update(referenceCounts=reference[j]["counts"],
                       referenceSaturated=reference[j]["saturated"], referenceCalibrated=blank)
            if ref is not None:
                row.update(incident=float(signal[j]), referenceIncident=float(ref[j]))
            if signal is not None and signal[j] > 0 and ref[j] > 0:
                if not width:
                    row["signal"] = float(ideal[j])
                elif relative is not None:
                    row["signal"] = -math.log1p(relative[j])/math.log(10)
                else:
                    row["signal"] = _log_ratio(ref[j],signal[j])
            else:
                row["signal"] = None
            value = (_log_ratio(blank,value) if
                     blank is not None and blank > 0 and value is not None and value > 0 else None)
        elif signal is not None:
            row["signal"] = float(signal[j])
        row["recovered"] = value
        rows.append(row)
    if any(row["recovered"] is None for row in rows):
        warnings.append("Clipping, zero efficiency or a nonpositive log input prevents inverse calibration in some bins.")
    if width:
        warnings.append("Calibration leaves the finite instrumental resolution in place.")
    signal_unit = "absorbance" if reference else "ions" if kind == "tof" else (
                  "incident quanta" if kind == "calibrate" else "photons")
    # Fields here are numeric or null. Zero and False are finite, while
    # both NaN and infinity pass the truth filter and must be checked.
    fields = chain.from_iterable(map(dict.values,chain(rows,extra.get("peaks", []))))
    _check(all(map(math.isfinite,filter(None,fields))), "Nonfinite output. Check magnitudes and units.")
    return dict(format="aether.observation-instrument.v1", kind=kind, axisUnit=unit,
                signalUnit=signal_unit, rows=rows, warnings=warnings, **extra)
