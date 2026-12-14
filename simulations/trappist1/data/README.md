# Data (Agol et al. 2021)

Copied unchanged from the public repository of Agol et al. 2021,
"Refining the Transit-timing and Photometric Analysis of TRAPPIST-1: Masses,
Radii, Densities, Dynamics, and Ephemerides", PSJ 2, 1
(https://github.com/ericagol/TRAPPIST1_Spitzer, `data/`, MIT License,
Copyright (c) 2020 Eric Agol; data archived at doi:10.5281/zenodo.4060252).

- `elements_noprior_students.txt`: maximum-likelihood transit-timing model.
  One row per body (star first): planet-to-star mass ratio, period [d],
  transit time t0 [BJD_TDB - 2,450,000], e cos(omega), e sin(omega),
  inclination [rad], longitude of ascending node [rad].
- `T1_timings_20191203.txt`: the 447 measured transit times used in the fit:
  planet (1 = b ... 7 = h), epoch, time [BJD_TDB - 2,450,000], uncertainty [d].
- `times_obs_and_posterior.txt`: the same, plus the mean and standard
  deviation of the times predicted by their posterior sample.
- `sources.txt`: telescope(s) for each of the 447 transits.
