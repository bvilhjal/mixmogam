import json,urllib.parse,urllib.request,time,datetime
def get(url):
    return json.load(urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'mixmogam-comparators'}),timeout=30))
pmids='40789918 39789286 41572430 42477114 41380687 41713425'.split()
q='(EXT_ID:('+' OR '.join(pmids)+') OR TITLE:"Computationally efficient whole-genome regression for quantitative and binary traits" OR TITLE:"Efficiently controlling for case-control imbalance and sample relatedness" OR TITLE:"Efficient Bayesian mixed-model analysis increases association power") AND SRC:MED'
url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode({'query':q,'format':'json','resultType':'core','pageSize':'25'})
data=get(url)
print(url,data['hitCount'])
rows=[]
for item in data['resultList']['result']:
    r={k:item.get(k) for k in ('title','authorString','journalTitle','pubYear','pmid','pmcid','doi','isRetracted','fullTextUrlList','pubTypeList')}
    r['journalTitle']=item['journalInfo']['journal']['title']
    rows.append(r)
    print(r['pmid'],r['pmcid'],r['doi'],r['title'],(item.get('abstractText') or '')[:1200])
    try:
        w=get('https://api.openalex.org/works/https://doi.org/'+r['doi']+'?select=id,is_retracted')
        r['openalex']=w
    except Exception as e: print(e)
    time.sleep(.25)
json.dump({'query':url,'retrieved':datetime.datetime.now(datetime.timezone.utc).isoformat(),'hits':data['hitCount'],'records':rows},open('records.json','w'),indent=2)
