# q k 1 outlier hai S110(paretic trial 2) jiski value 0.08nlaps hai or after calculation wo 196s time per lap de raha hai which is unrealistic or saray results ko skew kr raha hai
# One outlier (Participant S110, paretic hand, Trial 2) completed
# only 0.08 laps. Dividing MT by such a small number produces an
# artificial time_per_lap (~196 s/lap), which is not physiologically
# meaningful and substantially skews the speed analysis.
#
# Trials with near-zero lap completion produce mathematically inflated time-per-lap values and do not represent an actual completed lap.
# time_per_lap: meaningful only if >= 1 lap completed
# nlaps < 1 are excluded from the time_per_lap calculation only.
# These trials remain available for all other outcome measures.
# NaN trials are automatically skipped by pandas mean()
df.loc[df['nlaps'] < 1.0, 'time_per_lap'] = np.nan

# Show excluded trials
low = df[df['nlaps'] < 1.0][['participant', 'group', 'hand', 'trial_no', 'MT', 'nlaps']]

if not low.empty:
    print("\nTRIALS EXCLUDED FROM time_per_lap ONLY (nlaps < 1):")
    print(low.to_string(index=False))
else:
    print("\nNo trials with nlaps < 1 found.")