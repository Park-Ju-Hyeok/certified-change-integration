# Addendum 1: Foundations (v0.1) and corrections

## Starting point
The initial outline proposed the change operator C_f(x,h) = f(x+h) - f(x) as a common basis for differentiation, integration and function analysis.
It contained: the composition law; recovery of f up to a constant; n-th differences; the statement that for continuous f, D^2 f = 0 means affine and D^n f = 0 means a polynomial of degree at most n-1;
Newton expansion and Newton-Cotes rules; impossibility of exact integration from finitely many values; and the midpoint error bound under a Hölder condition.
These are classical facts and are used as such.

## Proposed "change-pattern signature" (J, O, H, K) and corrections
- Oscillation: `limsup|C| - liminf|C|` misses sign-only oscillation (f(0)=0, f=1 on nonzero rationals, -1 on irrationals gives 0). Use `limsup C - liminf C`.
- Scaling exponent H: undefined when C=0. Define with liminf and set H = infinity in that case.
- For continuous f, J = 0 and O = 0, so they carry no information.
- |D^2 f| cannot distinguish x^2 from -x^2. The signed second difference determines a continuous f up to an affine term.
- Without continuity, D^2 f = D^2 g means f - g is an additive function plus a constant.

## Change of goal
"Detect regularity from data" is impossible (paper, Proposition 1). The goal became:
**data about changes + a certificate -> an interval guaranteed to contain the true value.**
