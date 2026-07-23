# Feature definitions

The model uses 150 sequence-derived features. Let `L` denote peptide length, `count(X)` the number of residues `X`, and `count(XY)` the non-overlapping count of dipeptide `XY`. Residue positions are zero-based in the implementation.

## Composition and size

- `length = L`
- `freq_X = count(X)/L` for each standard amino acid
- `aa_diversity = number of distinct residues/L`
- `molecular_weight = sum of free-amino-acid average molecular masses - 18.02 × (L - 1)`

## Acidic and charge-related descriptors

Let `A- = count(D) + count(E)` and `A+ = count(R) + count(K) + count(H)`.

- `acidic_count = A-`
- `acidic_frequency = A-/L`
- `net_charge = A+ - A-`
- `charge_density = (A+ - A-)/L`
- `charge_balance = (A+ - A-)/(A+ + A- + 10^-6)`
- `max_acidic_streak` is the longest consecutive run of D/E residues
- `acidic_position_score` assigns weights of 3.0 to an N-terminal D/E, 2.0 to a C-terminal D/E, 1.5 to other positions among the first three residues, 1.2 to other positions among the last three residues, and 1.0 elsewhere

## Hydrophobicity descriptors

Kyte-Doolittle hydrophobicity values are used.

- `avg_hydrophobicity`: arithmetic mean
- `hydrophobicity_std`: population standard deviation
- `hydro_N_term` and `hydro_C_term`: terminal-residue values
- `hydro_moment`: normalized vector sum around a full sequence-length angular cycle

## Taste-related sequence descriptors

Umami-associated dipeptides: EE, ED, DE, DD, EG, GE, EA, AE, EK, KE, ES, SE, EP, PE, EV, and VE.

Bitter-associated dipeptides: FF, LL, VV, II, PP, FL, LF, FP, PF, YF, FY, YW, WY, LP, PL, IP, and PI.

The schema includes individual counts and frequencies, weighted umami and bitter scores, and `umami_bitter_ratio`.

## Terminal and categorical features

The feature matrix includes ordered terminal residue-class indicators, N- and C-terminal residue identity indicators, and three peptide-length categories: short (`L <= 5`), medium (`6 <= L <= 10`), and long (`L >= 11`).

The complete ordered schema is provided in `data/feature_schema_150.csv`.
