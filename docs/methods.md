# Interpreting a candidate event

## Elastic reference

For a frictionless sphere of radius R on an elastic half-space, the reduced modulus combines the specimen and tip compliances.

$$
1/E^* = (1-\nu_s^2)/E_s + (1-\nu_t^2)/E_t
$$

With approach h, the contact radius, force and peak pressure are

$$
a=\sqrt{Rh},\qquad P=\frac{4}{3}E^*ah,\qquad p_0=\frac{3P}{2\pi a^2}.
$$

The Python functions use SI units. The CSV reports nm and mN. The fractional deficit is 1 − measured load / Hertz load. It is blank at zero reference load. Compliance, surface contact errors, geometry and inelastic deformation can all change the deficit.

The example reaches h/R = 0.02. At 2 µm depth with a 5 µm tip, h/R = 0.4. At that depth the small-contact assumption is questionable. Check the actual cap-to-cone transition and plastic deformation before using an elastic reference.

## Screening rule

For each pair with increasing depth, flag the second sample if the previous load minus the current load meets or exceeds the positive threshold. The reported drop is the net loss over that sample interval. The underlying load can rise during the interval, so the net loss can be smaller than the imposed offset.

The default 0.5 mN threshold is illustrative. Estimate noise on stable loading segments and repeat the analysis across thresholds and sampling rates. Consecutive flagged steps may belong to one event. Gradual changes, holds and load-controlled displacement bursts require separate analysis.

## Experimental checks

Synchronize event times with in situ imaging and instrument feedback. Compare interrupted indents immediately below and above the candidate depth. Record cracks observed without a detected drop and drops without a visible crack. Check for feedback oscillations, slip bursts and subsurface damage before attributing a drop to fracture.

