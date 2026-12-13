from playwright.sync_api import sync_playwright
import pathlib,json
p=pathlib.Path(__file__).resolve().parent/'index.html'
checks=[]
with sync_playwright() as pw:
 b=pw.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox'])
 page=b.new_page(viewport={'width':1280,'height':900}); errors=[]; requests=[]
 page.on('pageerror',lambda e: errors.append(str(e)))
 page.on('request',lambda r:requests.append(r.url))
 page.context.set_offline(True); page.set_content(p.read_text())
 def ck(name,condition):
  checks.append({'check':name,'passed':bool(condition)}); assert condition,name
 ck('pilot HBB loaded','rs334' in page.locator('#status').inner_text())
 ck('HbS evidence visible','15333' in page.locator('#detail').inner_text())
 opts=page.locator('#allele option').all_text_contents(); idx=next(i for i,x in enumerate(opts) if x.endswith('→ G'))
 page.select_option('#allele',str(idx)); text=page.locator('#detail').inner_text(); ck('Hb G-Makassar distinct','15175' in text and '15333' not in text); ck('no invented frequency for fourth allele','not evaluated' in text)
 idx=next(i for i,x in enumerate(opts) if x.endswith('→ C')); page.select_option('#allele',str(idx));ck('unmatched pilot allele withheld','No exact ClinVar match' in page.locator('#detail').inner_text())
 page.click('#example');ck('benchmark example loaded','rs10033581' in page.locator('#status').inner_text());ck('unmatched alternative does not inherit classification','No exact ClinVar VCF match' in page.locator('#detail').inner_text());page.select_option('#allele','1');ck('exact alternative evidence available','348325' in page.locator('#detail').inner_text());ck('benchmark condition limitation shown','Condition-specific XML was not fetched' in page.locator('#detail').inner_text())
 page.fill('#query','rs999999999999999');page.click('button[type=submit]');ck('unknown ID handled','Not in this frozen snapshot' in page.locator('#status').inner_text() and not page.locator('#detail').inner_text())
 page.fill('#query','rs334');page.click('button[type=submit]');page.set_viewport_size({'width':375,'height':812});ck('mobile no horizontal page overflow',page.evaluate('document.documentElement.scrollWidth <= innerWidth'));ck('no network calls',not any(r.startswith(('http://','https://')) for r in requests));ck('no JavaScript errors',not errors)
 b.close()
p.parent/'browser_tests.json'.write_text(json.dumps(checks,indent=2));print(len(checks),'passed')
