"""arXiv API metadata searches, saved locally only for reference checks."""
import requests,sys
import xml.etree.ElementTree as ET
q=sys.argv[1]
r=requests.get('https://export.arxiv.org/api/query', params={'search_query':q,'max_results':int(sys.argv[2]) if len(sys.argv)>2 else 15},timeout=30)
if r.status_code!=200: print(r.status_code,r.text[:100]);sys.exit(0)
for e in ET.fromstring(r.content).findall('{*}entry'):
 print(e.findtext('{*}id').split('/abs/')[-1], ' '.join(e.findtext('{*}title').split()),', '.join(a.findtext('{*}name') for a in e.findall('{*}author'))[:110])
