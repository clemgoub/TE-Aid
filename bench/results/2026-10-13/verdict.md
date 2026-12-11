# Benchmark verdict: 2026-10-13

TE-Aid 61e87e3227, protocol ce5151613ccf3a48b58a0b41ffe82678407af20c, signed: True.

Thresholds: contradiction_ceiling 0.025, agreeing_kept 0.94, a1_lower_bound 0.85, a2_median_span 0.8, a2_high_span 0.9, a2_high_share 0.6, a4_cost_ratio 2.0

## maverick

Question 1 on this set alone, floor per E-value: E <= 0.001: 0.0, E <= 1e-05: 0.0, E <= 1e-10: 0.0

- A1: FAIL {"regions": 69, "found": 56, "wilson": [0.7038706402339336, 0.8864525172150917]}
- A2: pass {"median_span": 1.0, "share_high": 1.0}
- A3: FAIL {"regions": 69, "missed": 13, "by_group": {"piggyBac": 0, "Maverick": 69, "Crypton": 0, "Penelope": 0}}
- A4: pass {"deep_median_s": 293.30949999999996, "default_median_s": 9.871, "timed_on": "timing", "ratio": 29.71426400567318}

## dmel

Question 1 on this set alone, floor per E-value: E <= 0.001: 0.6, E <= 1e-05: 0.6, E <= 1e-10: 0.6

- A1: FAIL {"regions": 504, "found": 252, "wilson": [0.45651354331154426, 0.5434864566884557]}
- A2: FAIL {"median_span": 0.4510493917154101, "share_high": 0.03571428571428571}
- A3: pass {"regions": 3, "missed": 0, "by_group": {"piggyBac": 3, "Maverick": 0, "Crypton": 0, "Penelope": 0}}
- A4: pass {"deep_median_s": 293.30949999999996, "default_median_s": 9.871, "timed_on": "timing", "ratio": 29.71426400567318}

## human

Question 1 on this set alone, floor per E-value: E <= 0.001: 0.1, E <= 1e-05: 0.0, E <= 1e-10: 0.0

- A1: FAIL {"regions": 1130, "found": 391, "wilson": [0.3188456807637562, 0.3742331026286293]}
- A2: FAIL {"median_span": 0.44120032441200324, "share_high": 0.0639386189258312}
- A3: FAIL {"regions": 6, "missed": 2, "by_group": {"piggyBac": 3, "Maverick": 0, "Crypton": 2, "Penelope": 1}}
- A4: pass {"deep_median_s": 293.30949999999996, "default_median_s": 9.871, "timed_on": "timing", "ratio": 29.71426400567318}

## Question 1 on dmel and human together

Smallest floor meeting both conditions on every species: E <= 0.001: none, E <= 1e-05: none, E <= 1e-10: 0.6

## A1-A4 pooled over dmel and human (A3 over every set)

- A1: FAIL {"regions": 1634, "found": 643, "wilson": [0.37010196373475984, 0.41742325849419976]}
- A2: FAIL {"median_span": 0.4426512968299712, "share_high": 0.05287713841368585}
- A3: FAIL {"regions": 78, "missed": 15, "by_group": {"piggyBac": 6, "Maverick": 69, "Crypton": 2, "Penelope": 1}}
- A4: pass {"deep_median_s": 293.30949999999996, "default_median_s": 9.871, "timed_on": "timing", "ratio": 29.71426400567318}

Hit tables (sha256) are listed in verdict.json.
