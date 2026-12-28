from playwright.sync_api import sync_playwright
from pathlib import Path
with sync_playwright() as p:
 b=p.chromium.launch(executable_path='/usr/bin/chromium',args=['--no-sandbox','--enable-unsafe-swiftshader'])
 t=b.new_page(viewport=dict(width=1220,height=950));errors=[];t.on('pageerror',lambda e:errors.append(str(e)))
 t.set_content(Path('demo.html').read_text());t.wait_for_timeout(800)
 t.screenshot(path='preview.png',full_page=True);t.set_default_timeout(3000)
 for k,v in [('24.3','1.76'),('26','12.86'),('25','3.53')]:
  t.get_by_text(k+' mm',exact=True).click();assert v in t.inner_text('#stat')
 for item in ['日常悬挂','短时拉拽','装夹']:
  t.get_by_text(item,exact=True).click();t.wait_for_function('document.querySelector("#map").naturalWidth>0')
 t.locator('#mu').press('ArrowRight');assert '3.68' in t.inner_text('#stat')
 t.click('#show');t.click('#reset')
 for a in t.locator('a').all():
  with t.expect_download() as d:a.click()
  assert d.value.path().read_bytes()==Path(d.value.suggested_filename).read_bytes()
 t.set_viewport_size({'width':390,'height':844});t.wait_for_function('document.body.scrollWidth<=390');assert t.evaluate('document.body.scrollWidth<=390')
 assert not errors,errors
 print('OK')
