"""Correct one GCM x SSP (1 or 3) of tmeanproj with NEX-GDDP-CMIP6 v1.2.
new = round(old + (v1.2 - v1.0), 2) at the calibrated city cell; the tmeanproj day -> file day mapping is
learned per year by matching old values to the v1.0 file (all cities). Unmatched days take the delta of the
nearest matched day. Writes out/<gcm>_ssp<s>/<year>.parquet and diag/<gcm>_ssp<s>.csv. Resumable."""
import sys, os, subprocess, time, numpy as np, pandas as pd, xarray as xr, pyarrow as pa, pyarrow.parquet as pq
gcm, ssp = sys.argv[1], sys.argv[2]; years = [int(y) for y in sys.argv[3].split(",")] if len(sys.argv) > 3 else range(2015, 2100)
scen = {"1": "ssp126", "3": "ssp370"}[ssp]
B = "https://nex-gddp-cmip6.s3.us-west-2.amazonaws.com/"
keys = pd.read_csv("keys_2015_2099.tsv", sep="\t"); keys = keys[(keys.gcm == gcm) & (keys.scen == scen)]
cells = pd.read_csv("city_cells.csv"); cities = cells.URAU_CODE.values; iy = cells.iy.values; ix = cells.ix.values
y0, y1 = iy.min(), iy.max() + 1
old = pq.read_table(f"old/{gcm}_ssp{ssp}.parquet").to_pandas()
old["date"] = pd.to_datetime(old["date"]); old["year"] = old.date.dt.year
od = f"out/{gcm}_ssp{ssp}"; os.makedirs(od, exist_ok=True); os.makedirs("diag", exist_ok=True); os.makedirs("tmp", exist_ok=True)
diagf = f"diag/{gcm}_ssp{ssp}.csv"
def fetch(key):
    p = f"tmp/{os.path.basename(key)}"
    for i in range(6):
        r = subprocess.run(["curl", "-sf", "--retry", "5", "--retry-delay", "10", "-o", p, B + key])
        if r.returncode == 0:
            try:
                ds = xr.open_dataset(p, decode_times=False); a = ds.tas.isel(lat=slice(y0, y1)).values[:, iy - y0, ix] - 273.15; ds.close()
                os.remove(p); return a.astype(np.float64)
            except Exception as e: print("read error", key, e, flush=True)
        time.sleep(30 * (i + 1))
    raise RuntimeError(f"download failed {key}")
for y in years:
    if os.path.exists(f"{od}/{y}.parquet"): continue
    k = keys[keys.year == y]
    k10 = k[k.ver == "v1.0"].key.iloc[0]; k12 = k[k.ver == "v1.2"].key.iloc[0]
    a10 = fetch(k10); a12 = fetch(k12)
    o = old[old.year == y].pivot(index="date", columns="URAU_CODE", values="value")[cities]
    W = o.values; dates = o.index
    r10 = np.round(a10, 2)
    err = np.stack([np.nanmean(np.abs(r10 - W[d][None, :]), axis=1) for d in range(W.shape[0])])  # tm day x file day
    j = err.argmin(1); e = err[np.arange(len(j)), j]; ok = e < 0.005
    delta_file = np.nan_to_num(a12 - a10)
    D = delta_file[j]
    if not ok.all():
        good = np.where(ok)[0]
        for d in np.where(~ok)[0]: D[d] = D[good[np.abs(good - d).argmin()]]
    new = np.round(W + D, 2)
    df = pd.DataFrame(new, index=dates, columns=cities).reset_index().melt(id_vars="date", var_name="URAU_CODE", value_name="value")
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), f"{od}/{y}.parquet")
    cm = (new - W).mean(0)
    pd.DataFrame([dict(gcm=gcm, ssp=ssp, year=y, n_days=len(j), n_matched=int(ok.sum()), max_match_err=float(e.max()),
        mean_delta=float((new - W).mean()), max_abs_delta=float(np.abs(new - W).max()), n_city_mean_gt_0p1=int((np.abs(cm) > 0.1).sum()),
        share_changed=float((np.abs(new - W) > 0.0049).mean()))]).to_csv(diagf, mode="a", header=not os.path.exists(diagf), index=False)
    print(gcm, ssp, y, "matched", int(ok.sum()), "/", len(j), "mean delta", round(float((new - W).mean()), 3), flush=True)
