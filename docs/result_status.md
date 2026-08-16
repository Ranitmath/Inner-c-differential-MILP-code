# Result Status

This file records the status of computational experiments.

## Verified results

| Experiment | Status | Paper usage |
|---|---|---|
| Local inner c-spectrum survey for 4-bit S-boxes | Verified | Used |
| Scalar-c benchmark | Verified | Used |
| AES representation diagnostic | Verified local diagnostic | Used |
| SKINNY-64 related-tweakey polynomial-dependence cases | Verified for listed cases | Used |
| KLEIN 4-round, polynomial 0x13, c=0x4 | Verified by solver optimality | Additional result |

## Extended runs

| Experiment | Status | Paper usage |
|---|---|---|
| KLEIN 4-round, polynomial 0x13, remaining c-values | Extended computation | Not used unless optimality is proved |
| Midori64 4-round polynomial variants | Extended computation | Not used unless optimality is proved |

A result is considered verified only when the corresponding solver output reports
optimality with zero gap, or when an independent verification script confirms the
claimed trail weight.
