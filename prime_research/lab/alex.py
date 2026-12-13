import requests,sys,re,hashlib,json
from pathlib import Path
def get(q,n=80,quiet=True):
 key='alex'+hashlib.sha1(q.encode()).hexdigest()[:12]+'.json'
 f=Path('lab/'+key)
 if not f.exists():
  params={'per_page':n,'select':'title,id,doi,cited_by_count,publication_year,authorships,abstract_inverted_index,primary_location,locations'}
  if q.startswith('F:'): params['filter']=q[2:]
  else: params['search']=q
  r=requests.get('https://api.openalex.org/works',params=params,timeout=25)
  if not r.ok:print(r.status_code,r.text[:200]);return []
  info=r.json();f.write_text(json.dumps(info))
 info=json.loads(f.read_text());out=[]
 for v in info['results']:
  idx=v['abstract_inverted_index'] or {}
  v.update(ab=' '.join(w for i,w in sorted((i,w) for w,ids in idx.items() for i in ids)),
    wid=v['id'].split('/')[-1],authors=', '.join(t['author']['display_name'] for t in v['authorships'])[:80])
  out.append(v)
 return out
if __name__=='__main__':
 for v in get(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 60):
  if len(sys.argv)>3 and not re.search(sys.argv[3],v['title'] or '',re.I):continue
  print(v['wid'], v['publication_year'],v['title'],v['doi'] or '',v['authors'])
