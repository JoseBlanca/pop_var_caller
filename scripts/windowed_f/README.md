# scripts/windowed_f: how the inbreeding-segment measurements were run

These scripts ran the measurements behind
`doc/devel/reports/windowed_inbreeding_2026-12-06.md` and
`doc/devel/reports/windowed_priors_2026-12-13.md`. They are kept as the record of what each
table in those reports was computed from.

**They do not run against today's `pvc`.** They name builds by path in worktrees that have
since been removed, and they drive the estimate through `call-from-psps` with the environment
variable `PVC_AUTOZYGOSITY=estimate|use|estimate-and-call`, on a parameters file fitted
beforehand. Since 2026-12-24 `estimate-parameters` estimates the segments, at the end of its
own fits, and `call-from-psps` only reads them (`doc/devel/ng/spec/local_autozygosity.md` §6).
Some also set switches removed earlier (`PVC_AUTOZYGOSITY_UNTRUSTWORTHY`,
`PVC_AUTOZYGOSITY_STRAY_READS`, `PVC_AUTOZYGOSITY_FREQUENCIES`).

To repeat one of these measurements with today's build:

| the scripts' arm | today |
|---|---|
| `base` (one coefficient per sample) | `pvc call-from-psps ... --no-inbreeding-segments` |
| `az` (`estimate-and-call`) | `pvc estimate-parameters ...`, then `pvc call-from-psps ...` with its file |
| `estimate` alone, keeping the emission file | `PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1 pvc estimate-parameters ...` |
| `use` on a segments file written by hand (the simulated truth) | not possible as it was: the segments file carries the digest of the parameters file and of the psps it was estimated from, and calling refuses another |

`PVC_AUTOZYGOSITY_PRIOR` and `PVC_AUTOZYGOSITY_CLUSTERS` are read by `estimate-parameters`.
