import boto3, os, pathlib, hashlib, json
from botocore.config import Config
from botocore.exceptions import ClientError
d=pathlib.Path("/data/sd-calibration-20261211/inputs/SanDiego"); d.mkdir(parents=True,exist_ok=True)
s=boto3.client("s3",endpoint_url=os.environ["MITUS_S3_ENDPOINT"],aws_access_key_id=os.environ["MITUS_S3_KEY"],aws_secret_access_key=os.environ["MITUS_S3_SECRET"],region_name="us-east-1",config=Config(signature_version="s3v4",s3={"addressing_style":"path"}))
inputs="inputs/SanDiego/v6_2026-12_published_proxies/"
base="local_run/v6_local_lwy2025_endyear_none_intv2027/"
files={
"SanDiego_CalibDat.rds":(inputs,"fdffc23c056d2df9e8566f103a9ef21a4886ff4454c37d403171bf653bb1921d"),
"SanDiego_ModelInputs.rds":(inputs,"f916b4025b70b1ca97f0cc05fe019d1c4351b8a8844db603511d9c93be3e6a40"),
"SanDiego_PopCountsByAge.rds":(inputs,"641277b6ca384ad20a23f623e07e4de54b0f39e3caf56d0ac73aad2aa3aca5a6"),
"SanDiego_DeathbyAge.rds":(inputs,"1fdccc03284c55a61a72f2bcd3838546e76c42902987118d72d661a49cc56cdd"),
"SanDiego_Location.rds":(inputs,"1b6802ca5c7bc59f7385439fea353c793ab3d64f8c6ff0dd5014a8bfceb3d6ee"),
"SanDiego_Param_2026-12-09.rds":(base,"84a874686ff0dd8a323df4d57e52913b6ec611e55cf7b68127ebef80a5a69488"),
"SanDiego_results_1.rds":(base,"337b8db10da6071a3c44930e0deab66a307699a20c46f75dbed21f9b9cd4d6c1")}
for name,(prefix,expected) in files.items():
    data=s.get_object(Bucket="resilienttb",Key=prefix+name)["Body"].read()
    digest=hashlib.sha256(data).hexdigest()
    if digest!=expected: raise RuntimeError("Input hash mismatch: "+name)
    (d/name).write_bytes(data)
    print("VERIFIED",name,digest,len(data),flush=True)
(d.parent/"manifest.json").write_text(json.dumps(files,indent=2))
