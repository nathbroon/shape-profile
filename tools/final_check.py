"""Final browser pass: run the congeneric series, screenshot both tabs, and
report what the MCS gives with and without explicit options."""

from playwright.sync_api import sync_playwright

URL = "http://127.0.0.1:8899/"
QUERY = "O=S(=O)(Nc1cccs1)c1ccc(Oc2ccccc2-c2ccccc2)c(C#N)c1"

MCS_JS = r"""
() => {
  const smis = RESULTS.slice().sort((a,b)=>b.score-a.score).slice(0,25).map(r=>r.smiles);
  const mk = () => { const l = new RDKit.MolList();
    smis.forEach(s => l.append(RDKit.get_mol(s))); return l; };
  const plain = RDKit.get_mcs_as_smarts(mk());
  const withOpts = RDKit.get_mcs_as_smarts(mk(), JSON.stringify({
    RingMatchesRingOnly: true, CompleteRingsOnly: true, Threshold: 0.8, Timeout: 15}));
  return {plain: plain.slice(0,120), plainLen: (plain.match(/#\d+/g)||[]).length,
          withOpts: withOpts.slice(0,120), optsLen: (withOpts.match(/#\d+/g)||[]).length};
}
"""


def main():
    with sync_playwright() as p:
        b = p.chromium.launch(args=["--no-sandbox", "--use-gl=swiftshader",
                                    "--enable-unsafe-swiftshader"])
        page = b.new_page(viewport={"width": 1500, "height": 1050})
        errs = []
        page.on("pageerror", lambda e: errs.append(str(e)))
        page.goto(URL, wait_until="domcontentloaded")
        page.wait_for_selector("#boot", state="detached", timeout=120000)
        page.fill("#query", QUERY)
        page.eval_on_selector_all(".lib", "e=>e.find(x=>x.dataset.id==='chembl_series_400').click()")
        page.click("#run")
        for _ in range(240):
            page.wait_for_timeout(1000)
            if "aligned in" in (page.inner_text("#status") or ""):
                break
        print("status:", page.inner_text("#status"))
        print("hits:", page.inner_text("#headstat").replace("\n"," "))
        print("mcs:", page.evaluate(MCS_JS))
        page.screenshot(path="/tmp/web_hits.png")
        page.eval_on_selector_all(".tab", "e=>e.find(x=>x.dataset.v==='trade').click()")
        page.wait_for_timeout(1200)
        page.screenshot(path="/tmp/web_trade.png")

        page.eval_on_selector_all(".tab", "e=>e.find(x=>x.dataset.v==='rg').click()")
        page.wait_for_timeout(12000)
        print("rg:", (page.inner_text("#rgOut") or "")[:220].replace("\n", " | "))
        print("cards:", page.eval_on_selector_all(".rgcard", "e=>e.length"))
        page.screenshot(path="/tmp/web_rg.png")

        # phone layout
        page.set_viewport_size({"width": 390, "height": 844})
        page.wait_for_timeout(1200)
        page.eval_on_selector_all(".tab", "e=>e.find(x=>x.dataset.v==='hits').click()")
        page.wait_for_timeout(600)
        page.screenshot(path="/tmp/web_phone.png")
        print("errors:", errs[:5])
        b.close()


if __name__ == "__main__":
    main()
