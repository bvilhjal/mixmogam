# Time inside the marker-specific code

This diagnostic was added during the cost run after the first two
discrete repeats had shown large differences between identical workers.
Keep all the original pairs and the original noise rule.

After the paired runs finish, use the same frozen source and panels.
For each layout exclude one priming fit, then instrument five warm marker
fits in a single process. Time the preparation of within-stratum standard
deviations and the application of the score variance separately, in wall
and process CPU seconds. Record their combined fraction of each full
instrumented GWAS call. Check every statistic against the uninstrumented
first marker worker on that layout. Keep the same single-thread limits.

This measures where the marker arm spends time. It does not estimate
a speed ratio, since the pooled arm also has calibration work and these
timers exclude shared setup, residual projection and any cache effects
on the solver. Use the paired workers for total wall time and peak RSS.
