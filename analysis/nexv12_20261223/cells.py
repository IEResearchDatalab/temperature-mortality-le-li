# Per-city NEX cell (sea cells skipped) that reproduces tmeanproj (searched within +-2 cells of the nearest), from ACCESS-CM2 SSP2-4.5 2015 v1.0.
import xarray as xr, pandas as pd, numpy as np
c = pd.read_csv("cities.csv"); tm = pd.read_csv("../../261222_nex/tm_access_2015.csv", parse_dates=["date"]); tm = tm[tm.ssp.astype(str)=="2"]
ds = xr.open_dataset("../../261222_nex/tas_day_ACCESS-CM2_ssp245_r1i1p1f1_gn_2015.nc"); lats=ds.lat.values; lons=ds.lon.values
iy=np.abs(lats[None,:]-c.lat.values[:,None]).argmin(1); ix=np.abs(lons[None,:]-np.mod(c.lon.values,360)[:,None]).argmin(1)
y0=iy.min()-2; y1=iy.max()+3; A = ds.tas.isel(lat=slice(y0,y1)).values - 273.15
w = tm.pivot(index="date", columns="URAU_CODE", values="tas_ACCESS_CM2")[c.URAU_CODE].values
out=[]
for i in range(len(c)):
    best=None
    for dy in range(-2,3):
        for dx in range(-2,3):
            v = A[:, iy[i]+dy-y0, (ix[i]+dx) % len(lons)]
            if np.isnan(v).all(): continue  # sea cell; a NaN here used to stick as the best match
            e = np.nanmean(np.abs(np.round(v,2)-w[:,i]))
            if best is None or e < best[0]: best=(e,dy,dx)
    out.append((c.URAU_CODE[i], iy[i]+best[1], (ix[i]+best[2]) % len(lons), best[1], best[2], best[0]))
o = pd.DataFrame(out, columns=["URAU_CODE","iy","ix","dy","dx","mae"]); o.to_csv("city_cells.csv", index=False)
print("moved from nearest:", ((o.dy!=0)|(o.dx!=0)).sum(), " max mae:", o.mae.max().round(4), " cities mae>0.006:", (o.mae>0.006).sum())
