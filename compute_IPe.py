"""

Dataset: (84 rows, 42 participants)
Stroke: - 21 participants × 2 hands (paretic, nonparetic) × 3 trials each
Control: - 21 participants × 2 hands (nonparetic, paretic) × 3 trials each
 

 
INSTRUCTIONS:
  1. Set CONTROL_DIR to your "control" folder
  2. Set STROKE_DIR  to your "stroke" folder
  3. Set OUTPUT_FILE to where you want results_IPe.csv saved
  4. Run: python compute_IPe.py
 
 
CORRECT DATASETS:
  Control : "control"  (externalRadius=376 in header)
  Stroke  : "stroke"  (externalRadius=376 in header)
 


Outputs:
  results_IPe.csv          — median(1 row per participant × hand) — R ke liye
  results_per_trial.csv    — per-trial (3 rows per participant × hand) — validation ke liye
"""
 
import re, sys
from pathlib import Path
import numpy as np
import pandas as pd
 

#  EDIT THESE THREE PATHS


CONTROL_DIR = Path(r"control")
STROKE_DIR  = Path(r"stroke")
OUTPUT_FILE = Path("results_IPe.csv")
OUTPUT_FILE_TRIAL = Path("results_per_trial.csv")   # per-trial results


 
TARGET_FS = 200.0   # Hz — resample to this rate |  signal ko is frequency par resample karna
K = np.sqrt(2 * np.pi * np.e)   # ≈ 4.1327  (MacKenzie's constant) |  MacKenzie ka constant
 
 

def parse_header(line):
    """
    Extract geometry from the CSV first-line header.
    CSV ki pehli line se geometry ka data nikalta hai
    (externalRadius, internalRadius, cursorRadius wagera)
    """
    def get(key):
        m = re.search(rf'{key}[\s;]+([\d.]+)', line)
        if not m:
            raise ValueError(f"Key '{key}' not found in header")
        return float(m.group(1))
    ext_r    = get('externalRadius')
    int_r    = get('internalRadius')
    cursor_r = get('cursorRadius')
    border_w = get('borderRadius')
    inner_limit = int_r + cursor_r
    outer_limit = ext_r - cursor_r - border_w
    return dict(
        centerX            = get('centerX'),
        centerY            = get('centerY'),
        tolerance_expected = outer_limit - inner_limit,   
        radius_expected    = (outer_limit + inner_limit) / 2.0,  # track ka expected radius
    )
 
 
def split_trials(df):
    """
    Split a file's data into individual trials (separated by timestamp==0).
     Puri data ko alag alag trials mein todhta hai.
    Jab timestamp==0 aata hai, naya trial shuru hota hai.
    Sirf woh trials rakhta hai jisme kam az kam 20 rows hon.
    """
    zero_idx = df.index[df['timestamp'] == 0].tolist()
    splits   = [-1] + zero_idx + [len(df)]
    trials   = []
    for i in range(len(splits) - 1):
        chunk = df.iloc[splits[i]+1 : splits[i+1]].copy()
        chunk = chunk[chunk['timestamp'] > 0]
        if len(chunk) >= 20:
            trials.append(chunk.reset_index(drop=True))
    return trials
 
 
def resample(time, signal):
    """
    Linearly resample signal to TARGET_FS.
    Signal ko TARGET_FS (200 Hz) par linearly resample karta hai
    taake sab files ka ek jaisa sampling rate ho.
    """
    tn = np.arange(time[0], time[-1], 1.0 / TARGET_FS)
    return tn, np.interp(tn, time, signal)
 
 
def compute_trial(trial_df, geom):
    """
    Compute IPe and related metrics for one trial.
   : Ek trial ke liye IPe aur dusre metrics calculate karta hai.
    - IPe    : Index of Effective Performance (bits/s) — performance ka andaza
    - IDe    : Effective Index of Difficulty
    - We     : Effective Width — cursor ka actual spread
    - Re     : Effective Radius — track ka average radius jo follow hua
    - Le     : Effective Path Length — kitna raasta tay kiya
    - bias   : We aur expected tolerance ka ratio (%) — kitna bahar gaya
    - error_rate : kitna waqt target se bahar tha (%)
    - nlaps  : kitne chakkar lagaye
    - MT     : Movement Time (seconds mein)
    """
    ts   = trial_df['timestamp'].to_numpy(dtype=float)
    time = (ts - ts[0]) / 1000.0              # ms → s | milliseconds ko seconds mein change kr raha
    x    = trial_df['mouseX'].to_numpy(float)
    y    = trial_df['mouseY'].to_numpy(float)
    ins  = trial_df['mouseInTarget'].to_numpy(float)
 
    # Signal ko 200 Hz par resample karo
    tn, xr = resample(time, x)
    _,  yr = resample(time, y)
    _,  ir = resample(time, ins)
    ir     = np.round(ir).astype(int)
 
    # Track-centered coordinates mein convert kar raha (Y axis screen ke liye flip hai)
    # Center se distance nikalna — screen coordinates mein Y ulta hota hai
    Xc = xr - geom['centerX']
    Yc = -(yr - geom['centerY'])
 
    # Polar coordinates: angle aur radius
    theta  = np.arctan2(Yc, Xc)   # angle
    tu     = np.unwrap(theta)      # continuous angle (chakkar count ke liye)
    nlaps  = abs((tu[-1] - tu[0]) / (2 * np.pi))  # total chakkar
    rho    = np.sqrt(Xc**2 + Yc**2)               # center se distance
 
    MT = tn[-1] - tn[0]                                   # Movement Time (s)
    We = K * np.std(rho - geom['radius_expected'], ddof=1) # Effective Width (bits formula)
    Re = np.mean(rho)                                      # Effective Radius
    Le = 2 * np.pi * Re * nlaps                            # Effective Path Length
 
    # IPe formula: Fitts' Law ki extended version circular track ke liye
    IPe  = (Le / We) / MT                                  # bits/s
    bias = (We / geom['tolerance_expected']) * 100.0       # % mein bias
 
    # Error rate: target se bahar wala waqt (angle ke mutabiq)
    inner_limit = geom['radius_expected'] - geom['tolerance_expected'] / 2.0
    outer_limit = geom['radius_expected'] + geom['tolerance_expected'] / 2.0
    inside  = ((rho > inner_limit) & (rho < outer_limit)).astype(int)
    dT   = np.concatenate([[0], np.diff(theta)])
    iout = np.where(ir == 0)[0]
    er   = (100.0 * np.sum(np.abs(dT[iout])) / np.sum(np.abs(dT))
            if np.sum(np.abs(dT)) > 0 else np.nan)
 
    return dict(
        IPe              = IPe,
        IDe              = Le / We,
        We               = We,
        Re               = Re,
        Le               = Le,
        bias             = bias,
        error_rate       = er,
        nlaps            = nlaps,
        MT               = MT,
        time_per_lap     = MT / nlaps if nlaps > 0 else np.nan,  # har chakkar mein laga waqt
        speed_laps_per_s = nlaps / MT,   # chakkar per second
        tolerance_expected = geom['tolerance_expected'],
        radius_expected    = geom['radius_expected'],
    )
 
 
def process_file(fp, group, pid, hand):
    """
    Process all trials in one CSV file.
     Ek CSV file ke sare trials process karta hai.
    File ka naam parse karta hai (participant ID aur hand),
    phir har trial ke liye compute_trial() call karta hai.
    """
    try:
        with open(fp, encoding='utf-8', errors='replace') as f:
            header_line = f.readline()
        geom   = parse_header(header_line)
        df     = pd.read_csv(fp, skiprows=3)
        df.columns = [c.strip() for c in df.columns]
        trials = split_trials(df)
    except Exception as e:
        print(f"  [ERROR] {fp.name}: {e}")
        return []
 
    rows = []
    for i, t in enumerate(trials):
        try:
            rows.append({
                'participant': pid,
                'group':       group,
                'hand':        hand,
                'trial_no':    i + 1,
                **compute_trial(t, geom),
            })
        except Exception as e:
            print(f"  [WARN]  {fp.name} trial {i+1}: {e}")
 
    if rows:
        print(f"  {fp.name}: {len(rows)} trials  "
              f"IPe={np.mean([r['IPe'] for r in rows]):.3f}")
    return rows
 
 

def main():
    # Validate folders exist 
    for label, folder in [("CONTROL", CONTROL_DIR), ("STROKE", STROKE_DIR)]:
        if not folder.exists():
            print(f"\nERROR: {label} folder not found:\n  {folder}")
            sys.exit(1)
 
    all_rows = []
 
    for group, folder in [('control', CONTROL_DIR), ('stroke', STROKE_DIR)]:
        csv_files = sorted(folder.glob("*.csv"))
        print(f"\n{'='*55}")
        print(f"{group.upper()} — {len(csv_files)} files found")
        print(f"  Folder: {folder}")
        print('='*55)
 
        if len(csv_files) == 0:
            print("  No CSV files found! Check the folder path.")
            continue
 
        # Quick geometry check on first file
        #  Pehli file ka externalRadius check karo — 376 hona chahiye
        with open(csv_files[0], encoding='utf-8', errors='replace') as f:
            first_header = f.readline()
        m = re.search(r'externalRadius[\s;]+([\d.]+)', first_header)
        if m:
            ext_r = float(m.group(1))
            print(f"  Geometry check: externalRadius={ext_r}  "
                  f"{'CORRECT (376)' if ext_r==376 else 'WARNING: expected 376, got '+str(ext_r)}")
 
        for fp in csv_files:
            parts = fp.stem.split('_')
            pid   = parts[0]         # Participant ID (e.g. S101, C101)
            hand  = parts[-1]        # 'nonparetic' ya 'paretic'
 
 
            all_rows.extend(process_file(fp, group, pid, hand))
 
    if not all_rows:
        print("\nNo valid data found. Check your folder paths.")
        sys.exit(1)
 
    # ── Aggregate: median of 3 trials per participant × hand 
    # Har participant ke har hand ke 3 trials ka median nikal raha
    df = pd.DataFrame(all_rows)
    
    metric_cols = ['IPe','IDe','We','Re','Le','bias','error_rate',
                   'nlaps','MT','time_per_lap','speed_laps_per_s']
    df_agg = (df.groupby(['participant','group','hand'])[metric_cols]
                .median()
                .reset_index())
    
    #Since extreme latency values can distort statistical analyses, outlier treatment was applied to minimize their influence, following the rationale described by Ratcliff (1993). 
    # Outlier treatment of S110 (stroke, paretic, trial 2) giving us the 196s time_per_lap value, which is an extreme outlier compared to the other values in the dataset. This outlier can significantly skew the results of our analysis.
    # To avoid removing or excluding any data point, we use the median approach for our final csv values to handle this outlier. 
 
    # ── Print summary ──
    print(f"\n{'='*55}")
    print(f"RESULTS — {len(df_agg)} rows  ({df_agg['participant'].nunique()} participants)")
    print('='*55)
 
    # ── IPe Summary ──
    print("\n── IPe (bits/s) ")
    print("  Paper: ctrl/np=10.40±2.01 | ctrl/p=8.73±1.80")
    print("         strk/np=7.59±2.61  | strk/p=5.39±2.69")
    for g, h in [('control','nonparetic'),('control','paretic'),
                 ('stroke','nonparetic'),('stroke','paretic')]:
        sub = df_agg[(df_agg['group']==g) & (df_agg['hand']==h)]['IPe']
        print(f"  {g}/{h}: {sub.mean():.3f} ± {sub.std(ddof=1):.3f}  n={len(sub)}")
 
    # ── Speed (time_per_lap) Summary ──
    #  Har chakkar mein kitna waqt laga (seconds mein) — speed ka andaza
    print("\n── Speed / Time per Lap (s/lap) ─")
    for g, h in [('control','nonparetic'),('control','paretic'),
                 ('stroke','nonparetic'),('stroke','paretic')]:
        sub = df_agg[(df_agg['group']==g) & (df_agg['hand']==h)]['time_per_lap']
        print(f"  {g}/{h}: {sub.mean():.3f} ± {sub.std(ddof=1):.3f}  n={len(sub)}")
 
    # ── Bias Summary 
    #  Bias batye ga ke participant track ki radius ka kitna % use kar raha tha
    print("\n── Bias (We/W ×100, %) ─")
    for g, h in [('control','nonparetic'),('control','paretic'),
                 ('stroke','nonparetic'),('stroke','paretic')]:
        sub = df_agg[(df_agg['group']==g) & (df_agg['hand']==h)]['bias']
        print(f"  {g}/{h}: {sub.mean():.3f} ± {sub.std(ddof=1):.3f}  n={len(sub)}")
 
    # ── Error Rate Summary 
    #  Kitna waqt (angle mein %) cursor target se bahar tha
    print("\n── Error Rate (%) ─")
    for g, h in [('control','nonparetic'),('control','paretic'),
                 ('stroke','nonparetic'),('stroke','paretic')]:
        sub = df_agg[(df_agg['group']==g) & (df_agg['hand']==h)]['error_rate']
        print(f"  {g}/{h}: {sub.mean():.3f} ± {sub.std(ddof=1):.3f}  n={len(sub)}")
 
    # ── Cell counts 
    print("\n── Cell counts ─")
    print(df_agg.groupby(['group','hand']).size().to_string())
 
    if len(df_agg) == 84:
        print("\n COMPLETE — 84 rows (21 control + 21 stroke × 2 hands)")

    else:
        print(f"\nSTATUS: Expected 84 rows, got {len(df_agg)}")
        missing = 84 - len(df_agg)
        print(f"  Missing {missing} rows — check for missing participant files")
        
 
    # ── Save ─
    # Data CSV mein save karo taake R mein use ho sake
    df_agg.to_csv(OUTPUT_FILE, index=False)

    # Per-trial results bhi save karo — validation ke liye
    df_trial = df[['participant','group','hand','trial_no'] + metric_cols].copy()
    df_trial.to_csv(OUTPUT_FILE_TRIAL, index=False)
    
 
if __name__ == "__main__":
    main()
 