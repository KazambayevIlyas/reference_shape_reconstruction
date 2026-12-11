from pathlib import Path
import argparse, re, sys, subprocess, hashlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent

def rebuild(sql, csv, out):
    pattern=r"\((\d+),'(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)',((?:(?:NULL|[-+\d.eE]+),){18})"
    rows=[[int(m[1]),m[2]]+[float(x) if x!='NULL' else np.nan for x in m[3][:-1].split(',')] for m in re.finditer(pattern,sql.read_text(encoding='utf-8-sig'))]
    a=pd.DataFrame(rows).set_index(0); assert a.index.is_unique and len(a)>0
    c=pd.read_csv(csv).set_index('water_id'); assert c.index.is_unique
    maps=pd.read_csv(ROOT/'data/field_mapping_zero_based.csv',index_col=0)
    x=pd.DataFrame(index=a.index); x['time']=pd.to_datetime(a[1])+pd.Timedelta(hours=5)
    for col in c.columns.drop('time'):
        x[col]=a[int(maps.iloc[2][col])]
        for lo,hi,i in [(1,1036,0),(1037,3402,1)]: x.loc[lo:hi,col]=a.loc[lo:hi,int(maps.iloc[i][col])]
    mask=(x.depth4.abs()<40)&(x.temp4>40)
    x.loc[mask,['depth4','temp4']]=x.loc[mask,['temp4','depth4']].to_numpy()
    x.index.name='water_id'; ids=c.index.intersection(x.index); x=x.loc[ids].sort_values('time')
    x.to_csv(out/'sql_reconstructed_dataset.csv')
    audit=pd.DataFrame(index=ids); audit['time_delta_hours']=(pd.to_datetime(c.loc[ids,'time'])-pd.to_datetime(a.loc[ids,1])).dt.total_seconds()/3600
    for col in c.columns.drop('time'): audit[col+'_match']=np.isclose(c.loc[ids,col],x.loc[ids,col],equal_nan=True)
    audit.to_csv(out/'row_audit.csv'); pd.Series(c.index.difference(ids),name='missing_id').to_csv(out/'missing_ids.csv',index=False)
    print(f'SQL rows: {len(a)}; matched: {len(ids)}/{len(c)}; depth/temp candidates: {mask.loc[ids].sum()}')
    print(audit.time_delta_hours.value_counts().head(10)); return out/'sql_reconstructed_dataset.csv'

def main():
    p=argparse.ArgumentParser(); p.add_argument('--tables-only',action='store_true'); p.add_argument('--prepare-only',action='store_true'); p.add_argument('--animation',action='store_true'); p.add_argument('--sql',type=Path,default=ROOT/'data/Talas_20261208_public.sql'); p.add_argument('--csv',type=Path,default=ROOT/'data/original_water_dataset.csv'); args=p.parse_args()
    out=ROOT/'Results'; out.mkdir(exist_ok=True); sql=rebuild(args.sql,args.csv,out)
    if args.prepare_only: return
    summaries=[]; sensitivity=[]
    for source,path in [('CSV',args.csv),('SQL',sql)]:
        for mad in [True,False]:
            name=source+('_MAD' if mad else '_NO_MAD'); dest=out/name
            cmd=[sys.executable,str(ROOT/'python/reference_shape_reconstruction.py'),str(path.resolve()),str(dest)]
            if not mad: cmd+=['--no-mad']
            if not args.animation: cmd+=['--no-animation']
            if args.tables_only: cmd+=['--tables-only']
            subprocess.run(cmd,check=True)
            for file,acc in [('table5_summary.csv',summaries),('sensitivity.csv',sensitivity)]:
                t=pd.read_csv(dest/'tables'/file); t.insert(0,'scenario',name); acc.append(t)
    pd.concat(summaries,ignore_index=True).to_csv(out/'comparison_metrics.csv',index=False)
    pd.concat(sensitivity,ignore_index=True).to_csv(out/'sensitivity_72.csv',index=False)
    (out/'input_SHA256.txt').write_text('\n'.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}' for f in [args.sql,args.csv]))
if __name__=='__main__': main()
