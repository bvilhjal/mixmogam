"""Reproduce the two-index search in a fresh directory with the protocol in search-log.md."""
import datetime, pathlib, json, re, sys, subprocess, urllib.parse, urllib.request, time
path = pathlib.Path('search-log.md')
queries = re.findall(r'^\d+\. `(.*?)`', path.read_text(), re.M)
for i,q in enumerate(queries,1):
    for order,kind in [('cited','cited_by_count'),('newest','publication_date')]:
        with path.open('a') as log:
            print(f'\n**Table {i*4-(3 if order=="cited" else 1)}. Europe PMC, Q{i}, {order}.**\n',file=log,flush=True)
            subprocess.run([sys.executable,sys.argv[1],'--query',q,'--since','2023-12-28','--until','2026-12-28','--label','Q'+str(i),'--sort',order,'--max','10'],stdout=log,stderr=log)
            print(f'\n**Table {i*4-(2 if order=="cited" else 0)}. OpenAlex, Q{i}, {order}.**\n',file=log)
            url='https://api.openalex.org/works?'+urllib.parse.urlencode({'search':q,'filter':'from_publication_date:2023-12-28,to_publication_date:2026-12-28','per_page':10,'sort':kind+':desc','select':'title,doi,publication_date,is_retracted,id'})
            print(datetime.datetime.now(datetime.timezone.utc).isoformat(),url,file=log)
            try:
                raw=json.load(urllib.request.urlopen(url,timeout=25))
                print('Hits',raw['meta']['count'],'shown',len(raw['results']),file=log)
                print('\n| Date | Title | DOI | Retracted | ID |\n|---|---|---|---|---|',file=log)
                for r in raw['results']:
                    print('|',r['publication_date'],'|',r['title'],'|',r['doi'],'|',r['is_retracted'],'|',r['id'],'|',file=log)
            except Exception as e:
                print(e,file=log)
        time.sleep(0.35)
