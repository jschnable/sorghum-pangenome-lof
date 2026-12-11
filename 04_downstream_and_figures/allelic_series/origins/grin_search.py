import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import re, html, urllib.request, urllib.parse, http.cookiejar, sys
def search(q):
    cj=http.cookiejar.CookieJar(); op=urllib.request.build_opener(urllib.request.HTTPCookieProcessor(cj))
    op.addheaders=[('User-Agent','Mozilla/5.0 (research lookup; Schnable lab)')]
    u='https://npgsweb.ars-grin.gov/gringlobal/search'
    t=op.open(u,timeout=60).read().decode()
    f={}
    for m in re.finditer(r'<input[^>]*>',t):
        s=m.group(0); n=re.search(r'name="([^"]+)"',s); v=re.search(r'value="([^"]*)"',s)
        if n and 'type="hidden"' in s: f[n.group(1)]=html.unescape(v.group(1)) if v else ''
    f['ctl00$MainContent$txtSearch']=q
    f['__EVENTTARGET']='ctl00$MainContent$btnSimple'; f['__EVENTARGUMENT']=''
    r=op.open(u,data=urllib.parse.urlencode(f).encode(),timeout=120).read().decode()
    return r
if __name__=='__main__':
    r=search(sys.argv[1]); open(sys.argv[2],'w').write(r)
    for row in re.findall(r'<tr.*?</tr>',r,flags=re.S):
        c=[html.unescape(re.sub(r'<[^>]+>','',x)).strip() for x in re.findall(r'<td.*?</td>',row,flags=re.S)]
        if len(c)>3: print(c[:10])
