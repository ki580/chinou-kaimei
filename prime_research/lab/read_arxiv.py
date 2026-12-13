"""Extract text and MathML alttext of arXiv HTML articles for local literature checks."""
import requests, sys, re
from html.parser import HTMLParser
from pathlib import Path

class Reader(HTMLParser):
    def __init__(self):
        super().__init__()
        self.out = []
        self.skip = 0
    def handle_starttag(self, tag, attrs):
        if tag in ['math','script','style','svg','figure','annotation']:
            self.skip += 1
        if tag=='math' and self.skip == 1:
            self.out.append('$'+dict(attrs).get('alttext','')+'$')
        if tag in ['h1','h2','h3','h4','h5','tr','p','li']:
            self.out.append('\n')
    def handle_data(self, data):
        if not self.skip: self.out.append(re.sub(r'\s+',' ',data))
    def handle_endtag(self,tag):
        if tag in ['math','script','style','svg','figure','annotation']:
            self.skip -= 1

for arxiv in sys.argv[1:]:
    r=requests.get('https://arxiv.org/html/'+arxiv,timeout=50)
    print(r.status_code,len(r.content),arxiv)
    if r.ok:
        parser=Reader()
        parser.feed(r.content.decode())
        out='\n'.join(x.strip() for x in ''.join(parser.out).splitlines() if x.strip())
        Path('lab/'+arxiv+'.txt').write_text(out,encoding='utf-8')
