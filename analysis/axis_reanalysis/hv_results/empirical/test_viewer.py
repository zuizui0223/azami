from playwright.sync_api import sync_playwright
from pathlib import Path
with sync_playwright() as m:
 b=m.chromium.launch(channel='chrome')
 p=b.new_page(viewport={'width':1080,'height':950})
 errors=[]
 p.on('pageerror',lambda e:errors.append(e))
 p.goto(Path('Explore.html').resolve().as_uri())
 assert p.locator('canvas').count()==4
 p.screenshot(path='/tmp/web.png')
 q=p.locator('canvas').first
 a=q.screenshot()
 p.mouse.move(245,290);p.mouse.down();p.mouse.move(340,330);p.mouse.up()
 assert a!=q.screenshot()
 p.locator('select').select_option(index=1)
 p.locator('input').last.uncheck()
 assert a!=q.screenshot()
 p.locator('button').click()
 assert a==q.screenshot()
 assert not errors,errors
 print('Passed rotation, layer, colour, reset.')
