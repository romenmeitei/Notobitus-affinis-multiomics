"""Run from the parent of 01_mzML. Optional argument is the parent of the four .d folders."""
import argparse,csv,hashlib,io,tempfile,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import unquote,urlparse
from collections import Counter
MANIFEST = {
  "01_mzML/positive/Rojen_powder_MS2.mzML": [
    "POS_sample",
    "5f6f4801d3f1400fa2e6a9e2c7ef44785faa04ddd92ff9cff7c0ca3f20b1637d",
    "Rojen_powder_MS2.d",
    {
      "AcqData/AcqMethod.xml": "3ae63d8d6f9352d1aa86504c99782eee2ae8a84d",
      "AcqData/ALS1.cd": "7365ed7c7cc6612fd2a8bcb63debd4d202afc3e0",
      "AcqData/ALS1.cg": "1073fdd7da0d187d32cc9ae8c79d31978b12eabe",
      "AcqData/Autotune.tun": "5d0095dcff49aa6382ebc5ea6eca07761e742670",
      "AcqData/BinPump1.cd": "3424cd819a3fb87976e12dfb421dbe1eaed076eb",
      "AcqData/BinPump1.cg": "5c70cb13b50cb142cbda95ab6cc937244b084882",
      "AcqData/Contents.xml": "a51347997597214745307513e50c7f18014612c6",
      "AcqData/DefaultMassCal.xml": "0468055a46f3fc2983888960bf2f85936e48af6d",
      "AcqData/DeviceConfigInfo.xml": "3a3d52d24d58d37cf17df1dff69a93241b39a788",
      "AcqData/Devices.xml": "afd3aec88670bc80e956bcd906ebad3f9dcc74f6",
      "AcqData/InstrConfig.pdf": "b55e34992bd1bf89d63aa7c365d22030aa44bc56",
      "AcqData/InstrConfig.xml": "c44b4abd32227341d3f6709baac1db1de192194b",
      "AcqData/MSActualDefs.xml": "a5757a2d134d0f94769fc1f14ca6d85b4b465dab",
      "AcqData/MSPeak.bin": "ce4c1fd2c970b4ae5acb3d1a10018cca1c74cdbd",
      "AcqData/MSPeriodicActuals.bin": "c833511ec3f2f5965d41c8b275df7da6613c9f86",
      "AcqData/MSProfile.bin": "a201b8bcd4c2c9d1dbcfbfdc049090d15fe0c162",
      "AcqData/MSScan.bin": "6b7580396ad7ede560797caca7866ca98c51105d",
      "AcqData/MSScan.xsd": "2ac0530dc76522f1f88510192d6e77c99fb1a4a7",
      "AcqData/MSTS.xml": "fbb64e53a139351108198e5ada3c170530502873",
      "AcqData/sample_info.xml": "cdcf98090de5849f7be356854f074145c6acc7c4",
      "AcqData/TCC1.cd": "bbe0f31176b8a0e5809408e3b53a7b526f987c1f",
      "AcqData/TCC1.cg": "4e22d21a033d81ad5d424f37ddeddd3d9fc500ab",
      "AcqData/TuneReportNegative.pdf": "cf3abdd16b9e263e407d4939bfe7ed630da03a8c",
      "AcqData/TuneReportPositive.pdf": "acfdc634ed4543efb876de415f557d91d977af05"
    }
  ],
  "01_mzML/positive/Solvent_MS2.mzML": [
    "POS_blank",
    "c52be827d7f1c6f392aa06439243fac9342d5007992c8574ea44317d146f6719",
    "Solvent_MS2.d",
    {
      "AcqData/AcqMethod.xml": "3ae63d8d6f9352d1aa86504c99782eee2ae8a84d",
      "AcqData/ALS1.cd": "7365ed7c7cc6612fd2a8bcb63debd4d202afc3e0",
      "AcqData/ALS1.cg": "37866e558b66ecfbd5631f7c56458097863abf92",
      "AcqData/Autotune.tun": "5d0095dcff49aa6382ebc5ea6eca07761e742670",
      "AcqData/BinPump1.cd": "c64ee9752526d0447953ba6a076800a98ca351be",
      "AcqData/BinPump1.cg": "e40398542c6d13d9aede76a32c618da9e5c1c087",
      "AcqData/Contents.xml": "341ef3ef7d2aa8ebbc6837c9d36fef164e140d2f",
      "AcqData/DefaultMassCal.xml": "0468055a46f3fc2983888960bf2f85936e48af6d",
      "AcqData/DeviceConfigInfo.xml": "3a3d52d24d58d37cf17df1dff69a93241b39a788",
      "AcqData/Devices.xml": "afd3aec88670bc80e956bcd906ebad3f9dcc74f6",
      "AcqData/InstrConfig.pdf": "48958342ed9ebf7afb474cab12e207116ad4d69c",
      "AcqData/InstrConfig.xml": "c44b4abd32227341d3f6709baac1db1de192194b",
      "AcqData/MSActualDefs.xml": "a5757a2d134d0f94769fc1f14ca6d85b4b465dab",
      "AcqData/MSPeak.bin": "6303eb77caae806e758e045374d75dcff46070bd",
      "AcqData/MSPeriodicActuals.bin": "b0ad29b082544688274449dd78ccb51ccecaa4fc",
      "AcqData/MSProfile.bin": "71675b7adfe864bce62f872311687c91382531de",
      "AcqData/MSScan.bin": "a321844a784194e2a56a673229e63006e44185bf",
      "AcqData/MSScan.xsd": "2ac0530dc76522f1f88510192d6e77c99fb1a4a7",
      "AcqData/MSTS.xml": "e4ea63122e59796e3f67f607f0ddb56f57d5c264",
      "AcqData/sample_info.xml": "9f0a47876274a12929f749adeed9c6edf79932a4",
      "AcqData/TCC1.cd": "bbe0f31176b8a0e5809408e3b53a7b526f987c1f",
      "AcqData/TCC1.cg": "e48070403133b49d7afe98db6570e7ca6a09e294",
      "AcqData/TuneReportNegative.pdf": "cf3abdd16b9e263e407d4939bfe7ed630da03a8c",
      "AcqData/TuneReportPositive.pdf": "acfdc634ed4543efb876de415f557d91d977af05"
    }
  ],
  "01_mzML/negative/neg-Rojen_powder_MS2.mzML": [
    "NEG_sample",
    "15908453bb3d558a67e3cf22f436d6fe37d1f3b2bafcedf7c90167eb47d2916c",
    "neg-Rojen_powder_MS2.d",
    {
      "AcqData/AcqMethod.xml": "dd76274eca500f0885b2c3fb2f21d9072db5c633",
      "AcqData/ALS1.cd": "7365ed7c7cc6612fd2a8bcb63debd4d202afc3e0",
      "AcqData/ALS1.cg": "04b7560f0e53dc6f38aa302ab57b6a95652ad489",
      "AcqData/Autotune.tun": "5d0095dcff49aa6382ebc5ea6eca07761e742670",
      "AcqData/BinPump1.cd": "c64ee9752526d0447953ba6a076800a98ca351be",
      "AcqData/BinPump1.cg": "4be98716df4e53e47764307bf3394248bcaa0169",
      "AcqData/Contents.xml": "8c25658b96a3ceefe3afa17b837808abc7046fe5",
      "AcqData/DefaultMassCal.xml": "0468055a46f3fc2983888960bf2f85936e48af6d",
      "AcqData/DeviceConfigInfo.xml": "3a3d52d24d58d37cf17df1dff69a93241b39a788",
      "AcqData/Devices.xml": "afd3aec88670bc80e956bcd906ebad3f9dcc74f6",
      "AcqData/InstrConfig.pdf": "93a2802423a359e001677c1425f1589899764b97",
      "AcqData/InstrConfig.xml": "c44b4abd32227341d3f6709baac1db1de192194b",
      "AcqData/MSActualDefs.xml": "a5757a2d134d0f94769fc1f14ca6d85b4b465dab",
      "AcqData/MSPeak.bin": "a9bc4cf6dbcb9a04bd82bd9fc98cdae584e379a0",
      "AcqData/MSPeriodicActuals.bin": "7ec4deca3933d9635aec0527fcffc3961faa9696",
      "AcqData/MSProfile.bin": "837ea43a65dfe2ef1cdf20a392e38d4c3c7a485c",
      "AcqData/MSScan.bin": "9aa9a436b0310b125f790d2619bd34145de54005",
      "AcqData/MSScan.xsd": "2ac0530dc76522f1f88510192d6e77c99fb1a4a7",
      "AcqData/MSTS.xml": "2d56433fc904608552271600ce32ef18e4a90403",
      "AcqData/sample_info.xml": "db92a72051754089bc1cb4698d1c4da01c68bbc8",
      "AcqData/TCC1.cd": "bbe0f31176b8a0e5809408e3b53a7b526f987c1f",
      "AcqData/TCC1.cg": "3240a050b379d5802cbcc629906721ca1fbcd6d1",
      "AcqData/TuneReportNegative.pdf": "cf3abdd16b9e263e407d4939bfe7ed630da03a8c",
      "AcqData/TuneReportPositive.pdf": "acfdc634ed4543efb876de415f557d91d977af05"
    }
  ],
  "01_mzML/negative/neg-Solvent.mzML": [
    "NEG_blank",
    "c825239f18040f35e7b1e1627a88705a0ddfe05a96ec57971b3b4eaad5eec991",
    "neg-Solvent.d",
    {
      "AcqData/AcqMethod.xml": "dd76274eca500f0885b2c3fb2f21d9072db5c633",
      "AcqData/ALS1.cd": "7365ed7c7cc6612fd2a8bcb63debd4d202afc3e0",
      "AcqData/ALS1.cg": "0e54abc0546aeef62266d2bc9edba1e226d7b640",
      "AcqData/Autotune.tun": "5d0095dcff49aa6382ebc5ea6eca07761e742670",
      "AcqData/BinPump1.cd": "c64ee9752526d0447953ba6a076800a98ca351be",
      "AcqData/BinPump1.cg": "a8466d94235d926ba5d555b10a455db16b3e57d4",
      "AcqData/Contents.xml": "284830c2772f409fad5d6063d2f6c4c0d2b4e264",
      "AcqData/DefaultMassCal.xml": "0468055a46f3fc2983888960bf2f85936e48af6d",
      "AcqData/DeviceConfigInfo.xml": "3a3d52d24d58d37cf17df1dff69a93241b39a788",
      "AcqData/Devices.xml": "afd3aec88670bc80e956bcd906ebad3f9dcc74f6",
      "AcqData/InstrConfig.pdf": "9f936e4d75fcc43a9973c7dda80c643b5ae5542f",
      "AcqData/InstrConfig.xml": "c44b4abd32227341d3f6709baac1db1de192194b",
      "AcqData/MSActualDefs.xml": "a5757a2d134d0f94769fc1f14ca6d85b4b465dab",
      "AcqData/MSPeak.bin": "d29ffa57e4b03f91c15b554128dc86b11cb6d177",
      "AcqData/MSPeriodicActuals.bin": "c64e8e7c9944286ac7e8f2e6cf8eedbddad5d260",
      "AcqData/MSProfile.bin": "dd8b58095eedd6ce126529d288528102be8d26dc",
      "AcqData/MSScan.bin": "d934fc2af5a02312d1134de60537ba753ddda962",
      "AcqData/MSScan.xsd": "2ac0530dc76522f1f88510192d6e77c99fb1a4a7",
      "AcqData/MSTS.xml": "9dbfa0ac40acc04a2ffee6c3ad815b415c831512",
      "AcqData/sample_info.xml": "9b8fc10b7814d9c499d116549d4cc38aaef7c511",
      "AcqData/TCC1.cd": "bbe0f31176b8a0e5809408e3b53a7b526f987c1f",
      "AcqData/TCC1.cg": "425d10608fe5d55192ce065877e1284ba63140ec",
      "AcqData/TuneReportNegative.pdf": "cf3abdd16b9e263e407d4939bfe7ed630da03a8c",
      "AcqData/TuneReportPositive.pdf": "acfdc634ed4543efb876de415f557d91d977af05"
    }
  ]
}
def run():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('source',nargs='?',type=Path)
    args=cli.parse_args()
    rows=[]; valid=True
    for name,ref in MANIFEST.items():
        role,expected,folder,members=ref
        parent=args.source
        if parent is None:
            path=Path(name)
            if not path.exists():
                print('Cannot find',name,'Run from the project root or supply a vendor parent folder.')
            else:
                with path.open('rb') as f:
                    if hashlib.file_digest(f,'sha256').hexdigest()!=expected:
                        raise SystemExit('Changed mzML file '+name)
                with path.open('rb') as stream:
                    for _,e in ET.iterparse(stream):
                        if e.tag.endswith('}sourceFile'):
                            uri=urlparse(e.get('location'))
                            if uri.scheme!='file' or uri.netloc:raise SystemExit('Supply a local vendor parent folder.')
                            parent=Path(unquote(uri.path).lstrip('/')).parent.parent
                            break
        counts=Counter()
        for rel,h in members.items():
            size=sha1=sha256=''
            try:
                if parent is None:raise FileNotFoundError()
                p=parent/folder/rel
                a=hashlib.sha1(usedforsecurity=False);b=hashlib.sha256();size=0
                with p.open('rb') as f:
                    for part in iter(lambda:f.read(1048576),b''):
                        size+=len(part);a.update(part);b.update(part)
                sha1=a.hexdigest();sha256=b.hexdigest()
                status='MATCH' if sha1==h else 'DIFFERENT'
            except FileNotFoundError: status='MISSING'
            except OSError: status='UNREADABLE'
            counts[status]+=1
            rows.append([role,folder,rel,size,h,sha1,sha256,status])
        print(role,folder,dict(counts))
        valid &= counts['MATCH']==len(members)
    buf=io.StringIO();writer=csv.writer(buf,delimiter='\t')
    writer.writerow('role folder file bytes expected_SHA1 actual_SHA1 SHA256 status'.split());writer.writerows(rows)
    with tempfile.NamedTemporaryFile(prefix='Agilent_check_',suffix='.zip',dir='.',delete=False) as f:
        with zipfile.ZipFile(f,'w',8) as z:z.writestr('source_check.tsv',buf.getvalue())
    print('Report only',f.name)
    if not valid:raise SystemExit('Some source files did not match or were unavailable. Keep the report.')
if __name__=='__main__':run()
