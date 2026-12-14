"""Drive the browser app headlessly: boot it, run an alignment on the small
demo library, and report console errors, timings and the top hits."""

import sys
from playwright.sync_api import sync_playwright

URL = "http://127.0.0.1:8899/"


def main() -> int:
    with sync_playwright() as p:
        browser = p.chromium.launch(args=[
            "--use-gl=swiftshader", "--enable-unsafe-swiftshader", "--no-sandbox",
        ])
        page = browser.new_page(viewport={"width": 1500, "height": 1050})
        msgs = []
        page.on("console", lambda m: msgs.append(f"{m.type}: {m.text}")
                if m.type in ("error", "warning") else None)
        page.on("pageerror", lambda e: msgs.append(f"pageerror: {e}"))

        page.goto(URL, wait_until="domcontentloaded")
        try:
            page.wait_for_selector("#boot", state="detached", timeout=120000)
            print("booted ok")
        except Exception:
            print("BOOT FAILED:", page.inner_text("#boot")[:300])
            print("console:", msgs[:10])
            browser.close()
            return 1

        print("profile rows:", page.eval_on_selector_all("#profbody tr", "e=>e.length"))
        print("properties:", page.evaluate("PROP_KEYS.join(',')"))
        print("workers:", page.evaluate("workerCount()"))

        page.select_option("#library", "cdk2_fragments")
        page.click("#run")
        for _ in range(180):
            page.wait_for_timeout(1000)
            if "done" in (page.inner_text("#status") or ""):
                break
            if page.inner_text("#error"):
                break
        print("timing:", page.evaluate("JSON.stringify(window.LAST_TIMING||{})"))
        print("status:", page.inner_text("#status"))
        print("error:", page.inner_text("#error"))
        print("rows:", page.eval_on_selector_all("#hits tbody tr", "e=>e.length"))
        print("top:", page.evaluate(
            "RESULTS.slice().sort((a,b)=>b.score-a.score).slice(0,5)"
            ".map(r=>[r.name, +r.shape.toFixed(3), +r.colour.toFixed(3),"
            " +r.property_score.toFixed(3), +r.score.toFixed(3)])"))
        print("viewinfo:", page.inner_text("#viewinfo"))
        page.screenshot(path="/tmp/web_hits.png")

        # R-group tab
        page.eval_on_selector_all("#viewtabs .chip", "e=>e.find(x=>x.dataset.v=='rg').click()")
        page.wait_for_timeout(9000)
        print("rg text:", (page.inner_text("#rgOut") or "")[:200].replace("\n", " | "))
        print("rg cards:", page.eval_on_selector_all(".rgcard", "e=>e.length"))
        page.screenshot(path="/tmp/web_rg.png")

        print("console:", msgs[:8])
        browser.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
