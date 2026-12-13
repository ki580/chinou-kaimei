import requests,sys
for t in sys.argv[1:]:
 try:
  r=requests.get('https://api.crossref.org/works',params={'query.title':t,'rows':3,'select':'title,DOI,is-referenced-by-count'},timeout=12)
  if not r.ok:print(r.status_code);continue
  for v in r.json()['message']['items']:
   print(v['title'][0],v['DOI'],v['is-referenced-by-count'])
   s=requests.get('https://api.openalex.org/works/https://doi.org/'+v['DOI'],timeout=10)
   if s.ok:print(s.json()['id'],s.json()['cited_by_count'])
 except Exception as e: print(e)
