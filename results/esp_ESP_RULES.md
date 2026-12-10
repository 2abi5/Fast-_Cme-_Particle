# Late peaks and the peak definition: rules

Written 2026-12-02, after the conf and threed stages and before any fit of this stage. AFTER-PRIMARY
STAGE on data already examined; every number is report only. It closes the last confound the
pre-submission panel named that our data can address (Seat 5, O8: "peak definition and ESP / shock-arrival
peaks at far observers; SolO/PSP global maxima").

## Why

The primary catalog's intensity is the first peak that is not an energetic-storm-particle (ESP) peak, so
shock-arrival enhancements are excluded by construction. SERPENTINE's Solar Orbiter and Parker Solar Probe
values are peak intensities of the event as a whole and are not filtered that way. If a late peak at a
far observer is a shock-arrival enhancement rather than the prompt event, model C25 reads intensity that
the primary catalog would never have listed, and the \PeriodLate{} widening could rest on it.

## The measure

For every added (eruption, observer) detection, the delay is the SERPENTINE p25MeV peak time minus the
eruption's anchor time (the catalog's solar-event hour, as the inventory records it). A prompt peak at
0.3 to 1 au arrives within hours; a shock arrival at those distances is typically a day or more. Cuts,
fixed here:
  E36  added detections with a delay above 36 h are dropped (PRIMARY);
  E24  above 24 h (sensitivity).
Entries whose peak date or time is missing keep their value and are counted; their number is reported.

## Fits

Model C25, exactly as the counted fit of ../c25 (the same inputs, the same equivalent unit, started from
the counted theta), on the added set each cut leaves. Reported for each: how many added detections the cut
drops and from which observer, s1_late, its standard error, z, the late ratio with the interval widened by
the registered k = 1.087, whether z exceeds the registered c = 1.96, the loss, and validity. Also reported
without any fit: the delay distribution, and how many delays exceed each cut.

## Reading rules

- If z stays at or above c under E36, the paper states that the declared widening does not rest on
  late, probably shock-associated peaks at the added observers.
- If z falls below c under E36, the paper states that the widening may rest on peaks the primary catalog's
  definition would have excluded, and that reading joins the reasons the period is reported as unresolved.
- E24 is reported beside E36 and settles nothing on its own.
- The primary sample is unaffected either way: its values are already first non-ESP peaks.

## Limits stated in advance

A delay cut is a proxy: it cannot tell a genuinely late prompt peak from a shock arrival, and a shock can
arrive early at 0.3 au. The cut is applied only to the added observers, because only they are unfiltered.
