"""Extract ACS PUMS model-aligned age/nativity counts with replicate-weight SE.
2021 uses 2010 PUMA geography; 2022-24 use 2020 geography.
County aggregation is permitted only if tracts establish exact nesting.
2025 PUMS release is TBD; do not impute or silently reuse 2024.
"""
import urllib.request, pathlib, hashlib, io, zipfile, json, csv, math, concurrent.futures
import pandas as pd
import numpy as np
out=pathlib.Path("results/pums");out.mkdir(parents=True,exist_ok=True)
sources={}
def fetch(url):
    req=urllib.request.Request(url,headers={"User-Agent":"MITUS academic research"})
    with urllib.request.urlopen(req,timeout=120) as r: data=r.read()
    sha=hashlib.sha256(data).hexdigest()
    print("SOURCE",url,sha,len(data),flush=True)
    sources[url]=sha
    return data
def crosswalk(v):
    url=f"https://www2.census.gov/geo/docs/maps-data/data/{'rel2020' if v==2020 else 'rel'}/{v}_Census_Tract_to_{v}_PUMA.txt"
    b=fetch(url); x=pd.read_csv(io.BytesIO(b),dtype=str,encoding="utf-8-sig")
    x.columns=[c.strip().upper() for c in x.columns]
    def pick(candidates):
        return next(c for c in candidates if c in x.columns)
    state=pick(["STATEFP","STATEFP10","STATE","STATEFP20"])
    county=pick(["COUNTYFP","COUNTYFP10","COUNTY","COUNTYFP20"])
    puma=pick(["PUMA5CE","PUMA5CE10","PUMA","PUMA5CE20","PUMA5"])
    x=x[x[state].str.zfill(2)=="06"].copy();x[county]=x[county].str.zfill(3);x[puma]=x[puma].str.zfill(5)
    sd=set(x.loc[x[county]=="073",puma]);others=set(x.loc[x[county]!="073",puma])
    assert sd and not sd.intersection(others),f"County not exact PUMA union: {sd.intersection(others)}"
    print("PUMA_NESTING",v,len(sd),",".join(sorted(sd)),flush=True)
    return sd
pumas={2010:crosswalk(2010),2020:crosswalk(2020)}
age_labels=["0_4","5_14","15_24","25_34","35_44","45_54","55_64","65_74","75_84","85p"]
bins=[0,5,15,25,35,45,55,65,75,85,120]
weights=["PWGTP"]+[f"PWGTP{i}" for i in range(1,81)]
def extract(year):
    url=f"https://www2.census.gov/programs-surveys/acs/data/pums/{year}/1-Year/csv_pca.zip"
    raw=fetch(url); sha=hashlib.sha256(raw).hexdigest(); sd=pumas[2010 if year==2021 else 2020]
    totals={loc:np.zeros((2,10,81),dtype=np.float64) for loc in ["CA","SanDiego"]}
    sample={loc:np.zeros((2,10),dtype=np.int64) for loc in totals}
    seen=set()
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
      members=[f for f in z.namelist() if f.lower().endswith(".csv") and ("psam_p" in f.lower() or "ss" in f.lower())]
      assert members,f"No person CSV in {z.namelist()}"
      for f in members:
        with z.open(f) as fp:
          for x in pd.read_csv(fp,usecols=["AGEP","NATIVITY","PUMA"]+weights,dtype={"PUMA":str},chunksize=25000):
            assert x["AGEP"].between(0,119).all() and x["NATIVITY"].isin([1,2]).all()
            p=x.PUMA.str.zfill(5);seen.update(p.unique())
            age=np.searchsorted(bins,x.AGEP.to_numpy(),side="right")-1
            nat=x.NATIVITY.to_numpy()-1
            for loc,mask in [("CA",np.ones(len(x),dtype=bool)),("SanDiego",p.isin(sd).to_numpy())]:
                np.add.at(totals[loc],(nat[mask],age[mask]),x.loc[mask,weights].to_numpy(dtype=np.float64))
                np.add.at(sample[loc],(nat[mask],age[mask]),1)
    assert sd<=seen, f"Missing SD PUMAs {sd-seen}"
    result=[]
    for loc,a in totals.items():
      for n,nat in enumerate(["usb","nusb"]):
        for i,age in enumerate(age_labels):
          v=a[n,i]; se=math.sqrt(4/80*sum((v[1:]-v[0])**2))
          result.append(dict(loc=loc,year=year,age_group=i+1,age=age,nativity=nat,population=int(v[0]),se=round(se,3),moe90=round(1.645*se,3),sample_n=int(sample[loc][n,i]),source=url,sha256=sha))
      print("PUMS_TOTAL",loc,year,int(a[:,:,0].sum()),int(a[1,:,0].sum()),"records",int(sample[loc].sum()),flush=True)
    return result
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    result=[r for rows in pool.map(extract,range(2021,2025)) for r in rows]
assert len(result)==160
with (out/"age_nativity_mitus.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=result[0]);w.writeheader();w.writerows(result)
(out/"sources.json").write_text(json.dumps(sources,indent=2))
for r in result: print("PUMS_STRATUM",json.dumps(r),flush=True)
