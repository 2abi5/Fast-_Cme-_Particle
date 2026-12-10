# Theory notes (draft for the paper)

Setup. An event has strength A and width w; an observer sits at distance d (degrees)
from the event's magnetic footpoint. Its log intensity is

    l = A - d^2 / (2 w^2) + e,   e ~ N(0, s^2),

and it is detected only when l > L (the detection limit). A catalog lists an event
only if at least one observer detects it.

## Proposition 1: the detection extent tracks strength, not width

    P(detected | d) = Phi( (A - L - d^2 / (2 w^2)) / s ).

It equals 1/2 at d_half = w * sqrt(2 (A - L)) for A > L. With w fixed, d_half grows
with A. If strength rises with CME speed, A = alpha + beta z with beta > 0, then
d_half(z) = w * sqrt(2 (alpha + beta z - L)) rises with speed although w does not.
Any "width" read from where events are detected (a detection window, a fitted
detection-probability profile, the longitude range of detections) inherits this.

Check against the data. With the real fitted strength slope, phase 1 shows a
flag-trained transformer reporting fast/slow window ratios of 1.53 to 2.02 (5% to
95%) when the true ratio is 1.

## Proposition 2: from detection flags alone, width is not identified

The flag likelihood depends on (A, w, s, L) only through

    a = (A - L) / s   and   b = 1 / (2 w^2 s).

Width enters only through w^2 s. If width and noise change together so that w^2 s
is constant, every flag probability is unchanged. So a model trained on flags can
fit the data perfectly with any width trend, provided the noise trend compensates;
its width is identified only under an assumption about the noise. Observing the
values of detected events (censored at L) identifies s from their spread, and then
w, given observers at several distances.

## Proposition 3 (to check by simulation): fitting detected values alone biases width the other way

Dropping non-detections truncates l from below: E[l | detected, d] exceeds
A - d^2 / (2 w^2), and the excess grows with d, because truncation is heavier far
from the footpoint. The fitted fall-off is therefore flatter (too wide), most of
all for weak events. If strength rises with speed, the fitted width should then
shrink with speed: the opposite false mechanism to proposition 1. To test as
phase 1b, with rules fixed first.

## Proposition 4 (to write): ignoring catalog selection

Conditioning on at least one detection changes the distribution of (A, e) among
listed events, and it does so as a function of both strength and the observers'
distances. The selection-corrected likelihood divides each event's likelihood by
P(at least one detection); without it, estimates of the strength slope and of the
event-to-event spread are biased. Size to be quantified by simulation (ablation).
