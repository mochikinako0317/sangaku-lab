// Real-browser checks of web/dist/index.html (Playwright, one process). node tools/e2e.mjs [--shots]
import { chromium } from 'playwright';
const url = 'file://' + new URL('../web/dist/index.html', import.meta.url).pathname;
const b = await chromium.launch(); let fail = 0;
const ok = (c, m) => { console.log((c ? '✓ ' : '✗ ') + m); if (!c) fail++; };
for (const [name, vp, scheme] of [['desktop', { width: 1280, height: 900 }, 'light'], ['mobile', { width: 390, height: 844 }, 'dark']]) {
  const p = await b.newPage({ viewport: vp, colorScheme: scheme }); const errs = [];
  p.on('pageerror', e => errs.push(e.message));
  await p.goto(url);
  const n = await p.evaluate(() => PROBS.length);
  ok(await p.locator('.tile').count() === n, `${name}: ${n} tablets in the gallery`);
  ok(await p.locator('#fig circle[fill]').count() === await p.evaluate(() => PROBS[0].c.length), `${name}: main figure draws every circle`);
  ok((await p.locator('#q').textContent()).includes('何倍か'), `${name}: question shown`);
  await p.click('#show');
  const ans = await p.locator('#ans').textContent();
  ok(ans.includes(await p.evaluate(() => PROBS[0].a)), `${name}: answer revealed (${ans.slice(0, 14)})`);
  await p.click('#show'); ok(await p.locator('#ans').isHidden(), `${name}: answer hides again`);
  await p.locator('.tile').nth(4).click();
  ok(await p.evaluate(() => location.hash) === '#5' && (await p.locator('#q').textContent()).includes('第5問'), `${name}: tile opens its problem`);
  await p.click('#play');
  ok((await p.locator('#step').textContent()).includes('はじめ'), `${name}: playback starts from the base figure`);
  ok(await p.locator('#fig circle[fill]').count() === 0, `${name}: base figure has no circles yet`);
  const steps = await p.evaluate(() => PROBS[4].steps.length);
  await p.waitForTimeout(900 * steps + 400);
  ok(await p.locator('#fig circle[fill]').count() === await p.evaluate(() => PROBS[4].c.length), `${name}: playback ends with the full figure`);
  const chip = p.locator('#kinds button').nth(2); const kind = await chip.textContent(); await chip.click();
  const want = await p.evaluate(k => PROBS.filter(q => q.k === k).length, kind);
  ok(await p.locator('.tile').count() === want, `${name}: filter「${kind}」shows ${want}`);
  await p.locator('#levels button').nth(1).click();
  const want2 = await p.evaluate(k => PROBS.filter(q => q.k === k && q.lv === '初級').length, kind);
  ok(await p.locator('.tile').count() === want2, `${name}: + level 初級 shows ${want2}`);
  await p.locator('.tile').first().click();
  await p.click('#how');
  const secs = await p.locator('#sol h3').count(), want3 = await p.evaluate(() => PROBS[cur].sol.secs.length);
  ok(secs === want3 && (await p.locator('#sol').textContent()).includes('倍'), `${name}: solution shows ${secs} circle sections and the answer`);
  ok(await p.locator('#sol .rad').count() >= 0 && await p.locator('#fig text').count() > 0, `${name}: figure has circle names`);
  await p.click('#mksheet');
  const n4 = await p.locator('#sheet .p').count();
  ok(n4 === Math.min(12, want2) && await p.locator('#sheet .answers li').count() === n4 && await p.locator('main').isHidden(), `${name}: problem sheet with ${n4} problems + answers`);
  await p.click('#back');
  ok(await p.locator('main').isVisible(), `${name}: back from the sheet`);
  ok(await p.evaluate(() => document.documentElement.scrollWidth <= innerWidth), `${name}: no horizontal scroll`);
  await p.goto(url + '#7'); ok((await p.locator('#q').textContent()).includes('第7問'), `${name}: #7 link opens problem 7`);
  ok(errs.length === 0, `${name}: no page errors ${errs.join(' ')}`);
  if (process.argv.includes('--shots')) {
    await p.goto(url + '#20'); await p.reload(); await p.click('#show'); await p.click('#how');
    await p.screenshot({ path: `results/shot-${name}.png`, fullPage: name === 'desktop' });
    await p.click('#mksheet'); await p.screenshot({ path: `results/shot-${name}-sheet.png`, fullPage: false });
  }
  await p.close();
}
await b.close(); console.log(fail ? `${fail} failed` : 'all passed'); process.exit(fail ? 1 : 0);
