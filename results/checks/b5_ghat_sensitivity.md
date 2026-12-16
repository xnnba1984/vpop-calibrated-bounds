# B5 sensitivity to Γ̂

Script: `code/checks/b5_ghat_sensitivity.py` (reads existing results only). Γ* follows the main rule (point estimate inside). MSC14864 uses the two-level model and is the same under every variant.

| Variant | 7 out-of-sample items: inside / compatible | Mean out-of-sample width | All 12 items: inside / compatible | Items outside the bounds (Γ̂) | Γ̂ by target |
|---|---|---|---|---|---|
| prespecified rule | 7/7 / 7/7 | 25.8 | 11/12 / 12/12 | DFI11565 300mg_Q4W_statin trough (3, compatible) | DFI11565 200mg trough 3; DFI11565 300mg trough 3; CL-1003 150mg trough 5; CL-1003 200mg trough 5; CL-1003 300mg trough 5; CHOICE I 300mg trough 5; CHOICE I 300mg trough 5; CHOICE II 150mg trough 5; CHOICE II 150mg avg9to12 5; NIPPON 150mg trough 5; NIPPON 150mg avg10_12 5 |
| CHOICE I merged | 7/7 / 7/7 | 25.8 | 11/12 / 12/12 | DFI11565 300mg_Q4W_statin trough (3, compatible) | DFI11565 200mg trough 3; DFI11565 300mg trough 3; CL-1003 150mg trough 5; CL-1003 200mg trough 5; CL-1003 300mg trough 5; CHOICE I 300mg trough 5; CHOICE I 300mg trough 5; CHOICE II 150mg trough 5; CHOICE II 150mg avg9to12 5; NIPPON 150mg trough 5; NIPPON 150mg avg10_12 5 |
| drop the two trials used by the original model | 6/7 / 7/7 | 20.4 | 10/12 / 12/12 | DFI11565 300mg_Q4W_statin trough (3, compatible), CHOICE I 300mg_Q4W_statin trough (2, compatible) | DFI11565 200mg trough 3; DFI11565 300mg trough 3; CL-1003 150mg trough 3; CL-1003 200mg trough 3; CL-1003 300mg trough 3; CHOICE I 300mg trough 2; CHOICE I 300mg trough 3; CHOICE II 150mg trough 3; CHOICE II 150mg avg9to12 3; NIPPON 150mg trough 3; NIPPON 150mg avg10_12 3 |
| drop the two and merge CHOICE I | 6/7 / 7/7 | 20.1 | 10/12 / 12/12 | DFI11565 300mg_Q4W_statin trough (3, compatible), CHOICE I 300mg_Q4W_statin trough (2, compatible) | DFI11565 200mg trough 3; DFI11565 300mg trough 3; CL-1003 150mg trough 3; CL-1003 200mg trough 3; CL-1003 300mg trough 3; CHOICE I 300mg trough 2; CHOICE I 300mg trough 2; CHOICE II 150mg trough 3; CHOICE II 150mg avg9to12 3; NIPPON 150mg trough 3; NIPPON 150mg avg10_12 3 |
| group by number of calibration arms | 6/7 / 7/7 | 21.1 | 10/12 / 12/12 | DFI11565 300mg_Q4W_statin trough (3, compatible), CHOICE I 300mg_Q4W_statin trough (2.5, compatible) | DFI11565 200mg trough 3; DFI11565 300mg trough 3; CL-1003 150mg trough 3; CL-1003 200mg trough 3; CL-1003 300mg trough 3; CHOICE I 300mg trough 2.5; CHOICE I 300mg trough 3; CHOICE II 150mg trough 3; CHOICE II 150mg avg9to12 3; NIPPON 150mg trough 3; NIPPON 150mg avg10_12 3 |
| add NIPPON (K = 6) | 7/7 / 7/7 | 25.8 | 11/12 / 12/12 | DFI11565 300mg_Q4W_statin trough (3, compatible) | DFI11565 200mg trough 3; DFI11565 300mg trough 3; CL-1003 150mg trough 5; CL-1003 200mg trough 5; CL-1003 300mg trough 5; CHOICE I 300mg trough 5; CHOICE I 300mg trough 5; CHOICE II 150mg trough 5; CHOICE II 150mg avg9to12 5; NIPPON 150mg trough 5; NIPPON 150mg avg10_12 5 |

## Reading

- Under the prespecified rule, 7/7 out-of-sample items are inside. Merging CHOICE I or adding NIPPON does not change this: Γ̂ is set by the Γ* = 5 of DFI11565.
- Dropping the two trials used by the original model, or grouping by number of calibration arms: 6/7 and 6/7 out-of-sample items inside; the item that drops out is the CHOICE I statin stratum, whose observed value is within sampling error (compatible 7/7, 7/7); the bounds narrow accordingly (mean 20.4, 21.1, versus 25.8).
- Implication: the 7/7 result depends on the prespecified rule counting DFI11565 among the earlier problems; 7/7 is the result under the prespecified rule.
- K/(K+1): prespecified rule K = 5 (83%); CHOICE I merged K = 4 (80%); NIPPON added K = 6 (86%).
