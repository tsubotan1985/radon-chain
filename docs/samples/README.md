# Sample data for the Rn/Tn ratio tab

Two synthetic data sets, generated with the app's own model plus Poisson counting noise, so the expected result is known. Use them to check that the input parsing and the fit behave as expected.

## `rntn-sample-A.csv`

```
elapsed_min,cpm
0,3693
1,3696
...
```

- Format: two columns (elapsed time, count rate), comma separated, header row.
- Time unit in the app: **min** (default).
- Conditions: sampling 60 min, delay before counting 10 min, background 1.5 cpm.
- Truth: Rn 30.0 Bq, Tn 15.0 Bq on the filter → **Tn/Rn = 0.50**.
- Fitted: Tn/Rn ≈ 0.46 (95% interval 0.39-0.53), R² ≈ 0.997, D_Rn ≈ 30.2, D_Tn ≈ 14.0.
- 90 one-minute intervals, i.e. 90 min of counting — the shortest span that still separates the two chains well.

## `rntn-sample-B.csv`

```
elapsed_s,cpm,interval_s
0,3320,60
60,3287,60
...
```

- Format: three columns (elapsed time, count rate, interval length), comma separated, header row.
- Time unit in the app: **s** (the header says seconds, but the app needs the selector set to `s`).
- Conditions: sampling 45 min, delay 5 min, background 2.0 cpm.
- Truth: Rn 20.0 Bq, Tn 50.0 Bq → **Tn/Rn = 2.50** (thoron dominated).
- Fitted: Tn/Rn ≈ 2.51 (2.38-2.64), R² ≈ 0.997.
- 120 intervals of 60 s (120 min of counting).

## Notes

- The parser accepts comma, tab or space separated values, skips header lines and `#` comments, and uses the first row as the start of counting.
- The third column (interval length) must be in the same unit as the time column. Without it the median spacing of the time axis is used.
- Both files start at t = 0. Samples that start at the delay (e.g. 10 min) are also accepted: the app shifts the axis and prefills the delay field.
