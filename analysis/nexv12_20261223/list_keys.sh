#!/usr/bin/env bash
# List NEX-GDDP-CMIP6 tas keys (v1.0 and corrected) for the 18 reissued GCMs, SSP1-2.6 and SSP3-7.0.
B="https://nex-gddp-cmip6.s3.us-west-2.amazonaws.com"
: > keys.tsv
for g in ACCESS_CM2 ACCESS_ESM1_5 BCC_CSM2_MR CMCC_ESM2 CanESM5 EC_Earth3 EC_Earth3_Veg_LR GFDL_ESM4 INM_CM4_8 INM_CM5_0 IPSL_CM6A_LR KACE_1_0_G MIROC6 MPI_ESM1_2_HR MPI_ESM1_2_LR MRI_ESM2_0 NorESM2_LM NorESM2_MM; do
  n=${g//_/-}
  for s in ssp126 ssp370; do
    tok=""; while :; do
      x=$(curl -s "$B/?list-type=2&prefix=NEX-GDDP-CMIP6/$n/$s/r1i1p1f1/tas/${tok:+&continuation-token=$tok}")
      echo "$x" | grep -o "<Key>[^<]*</Key>" | sed "s#<Key>##;s#</Key>##" | awk -v g=$g -v s=$s "{print g\"\t\"s\"\t\"\$0}" >> keys.tsv
      echo "$x" | grep -q "<IsTruncated>true" || break
      tok=$(echo "$x" | grep -o "<NextContinuationToken>[^<]*" | sed "s#<NextContinuationToken>##" | python3 -c "import sys,urllib.parse;print(urllib.parse.quote(sys.stdin.read().strip(),safe=\"\"))")
    done
  done
done
wc -l keys.tsv
