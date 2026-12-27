import json, numpy as np, pandas as pd
from astra.validation.crossmatch import horizons_ephemerides
from astra.tracking.astrometry import angular_separation_arcsec

fid = 5
proc = f'data/processed/nyenyezi002/field_{fid:02d}'
exps = json.load(open(f'{proc}/exposure_metadata.json'))
mjds = np.array([e['mid_exposure_mjd'] for e in exps])
ra_c = float(np.median([e['crval1'] for e in exps]))
dec_c = float(np.median([e['crval2'] for e in exps]))
z = np.load(f'{proc}/sbdb_field_tracks.npz', allow_pickle=False)
sep = np.asarray(angular_separation_arcsec(z['ra'], z['dec'], ra_c, dec_c))/3600
n_in = np.sum(sep <= 0.125, axis=1)
order = np.argsort(-n_in)[:60]
print('cutout center', ra_c, dec_c, 'objects with >=1 epoch inside:', np.sum(n_in>=1), '>=2:', np.sum(n_in>=2))
det = pd.read_csv(f'{proc}/detections.csv', keep_default_na=False)
byd = {oid: g for oid, g in det.groupby('obsid')}
for k in order:
    desig = str(z['pdes'][k]); n = int(n_in[k])
    if n < 2: continue
    try:
        eph = horizons_ephemerides(desig, mjds, cache_dir='data/processed/horizons_cache')
    except Exception as exc:
        print(desig,'horizons err',str(exc)[:80]); continue
    hits=[]
    for j,e in enumerate(exps):
        g = byd.get(e['obsid'])
        if g is None: continue
        s = np.asarray(angular_separation_arcsec(g['ra'].to_numpy(dtype=float), g['dec'].to_numpy(dtype=float), eph.loc[j,'RA'], eph.loc[j,'DEC']))
        idx = int(np.argmin(s))
        if s[idx] <= 5:
            hits.append((e['obsid'][:16], round(s[idx],2), g.iloc[idx]['origin'], round(float(g.iloc[idx]['snr']),1), round(float(eph.loc[j,'V']),1)))
    if hits:
        print(desig,'n_in',n,'V',round(float(eph['V'].min()),1),'MATCHES',hits)
