# Repeated matrix encryption as a discrete dynamical system

MATLAB/Octave code for the Experiential Learning project in **Matrix Algebra and Calculus (25BSMA01)**, Jain (Deemed to be University).

The project studies the cipher

```
C_n = M K^n        (plaintext M, key matrix K, n rounds)
```

as a discrete dynamical system. The eigenvalues of K predict how the ciphertext grows or decays, how fast cond(K^n) destroys the plaintext under finite precision, and how quickly the ciphertext rows leak the dominant eigenvector of K. The code checks each prediction numerically, compares three improved key designs (integer, modulo 251, real orthogonal), and runs two attacks that recover any linear key exactly.

## Team

| Name | USN |
|---|---|
| Arnav Srivastava | 26BTRCC007 |
| Arpith Sivaramakrishnan | 26BTRCC008 |
| Ashutosh Soni | 26BTRCC009 |
| Dhruv Vaishnav | 26BTRCC019 |
| Kushagra Jaju | 26BTRCC029 |
| Mohammad Sheeban | 26BTRCC034 |
| Dhruv Agarwal | 26BTRCC061 |

Guide: Dr. Manohar Kumar

## How to run

Open MATLAB (or GNU Octave) in this folder and type:

```matlab
run_all
```

This runs all 37 theory checks, every demo and the comparison in about 10 seconds. It prints the results to the console and writes every figure to `figures/` as PNG files. No toolbox is needed. All random data come from a fixed-seed generator (`det_ints.m`), so MATLAB and Octave give the same numbers.

To run one part on its own, call its function, for example `test_theory` or `demo_vulnerable`.

## What to expect

`sample_output.txt` holds the console output from the report. The main results:

- `test_theory`: ALL 37 CHECKS PASSED
- Vulnerable key K = [3 2 1; 1 1 1; 1 1 2]: eigenvalues 4.4909, 1.3434, 0.1658; rows align with the dominant eigenvector at rate 0.2991 per round; cond(K^n) grows about 27.09 times per round
- Monte Carlo on 300 random unimodular keys: 300/300 exact decryption and key recovery; alignment rate within 10% of theory for 183/199 keys, conditioning rate for 196/199
- Storage-precision simulation: the round where the plaintext is lost is predicted to within one round for every precision from 1e-14 to 1e-4
- Mod-251 key: order 15,813,250; exact decryption after 10^6 rounds, but three known plaintext blocks still recover the effective key

## Files

| Group | Files | Purpose |
|---|---|---|
| Entry point | `run_all.m` | Runs everything below |
| Specification | `spec_keys.m` | Every key and message used in the project |
| Core | `encrypt_rounds.m`, `decrypt_rounds.m`, `safe_mult.m` | n rounds of encryption and decryption; integer products are refused before they pass 2^53 |
| Analysis | `check_key.m`, `check_key_mod.m`, `cond_power.m` | Stability class, conditioning, period, fixed coordinates, mixing |
| Attacks | `attack_known_plaintext.m`, `attack_consecutive.m`, `attack_alignment.m` | K = M^-1 C_1, K = C_n^-1 C_(n+1), and the ciphertext-only eigenvector leak |
| Experiments | `demo_vulnerable.m`, `demo_real_decay.m`, `demo_improved.m`, `demo_continuous.m`, `compare_systems.m`, `demo_text.m` | Figures and tables of the report |
| Validation | `test_theory.m`, `validate_random_keys.m`, `sim_noise_threshold.m` | 37 hand-derived checks, Monte Carlo, precision simulation |
| Arithmetic mod p | `mod_inv.m`, `mod_det.m`, `mod_pow.m`, `mod_order.m`, `mod_scalar_inv.m` | Inverse, determinant, fast power and order over GF(p) |
| Utilities | `det_ints.m`, `rel_noise.m`, `save_fig.m` | Reproducible random integers, storage noise, figure output |

The full derivations are in the project report.
