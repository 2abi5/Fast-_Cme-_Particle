# Simulation check of the real-data analyses: result

Source: `rows_simchecks_5000_1bbdc07de2a2.jsonl`. Counted checks R1 to R3. Conditions from REAL_DATA_RULES.md section 7.

**Simulation complete (4 x 100 data sets): yes**

- PASS: (a) no width change: 'holds' in at most 10% (C_N8, C_N9)
- PASS: (b) width slope 0.20: 'holds, positive' in at least 80% (C_P2, C_P3)
- PASS: (c) primary or a counted check not interpretable in at most 5% (every scenario)

**Automatic real run allowed: yes**

| Scenario | Data sets | 'Holds' (either sign) | 'Holds, positive' | Not interpretable | Median s1 | Verdicts |
|---|---|---|---|---|---|---|
| C_N8 | 100 | 0.02 | 0.00 | 0.01 | -0.005 | {'not declared': 96, 'check disagrees': 2, 'holds, negative': 2} |
| C_N9 | 100 | 0.01 | 0.01 | 0.00 | -0.007 | {'not declared': 99, 'holds, positive': 1} |
| C_P2 | 100 | 1.00 | 1.00 | 0.00 | +0.183 | {'holds, positive': 100} |
| C_P3 | 100 | 1.00 | 1.00 | 0.00 | +0.184 | {'holds, positive': 100} |
