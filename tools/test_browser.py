"""Drive the browser app headlessly: boot, run a search on a bundled library,
exercise the profile curves, the trade-off plot and the R-group tab, and
report console errors plus screenshots."""

import sys
from playwright.sync_api import sync_playwright

URL = "http://127.0.0.1:8899/"


def main() -> int:
    library = sys.argv[1] if len(sys.argv) > 1 else "cdk2_fragments"
    with sync_playwright() as p:
        browser = p.chromium.launch(args=[
            "--use-gl=swiftshader", "--enable-unsafe-swiftshader", "--no-sandbox"])
        page = browser.new_page(viewport={"width": 1600, "height": 1000})
        msgs = []
        page.on("console", lambda m: msgs.append(f"{m.type}: {m.text}")
                if m.type == "error" else None)
        page.on("pageerror", lambda e: msgs.append(f"pageerror: {e}"))

        page.goto(URL, wait_until="domcontentloaded")
        try:
            page.wait_for_selector("#boot", state="detached", timeout=120000)
        except Exception:
            print("BOOT FAILED:", page.inner_text("#boot")[:300], msgs[:5])
            browser.close()
            return 1
        print("booted · curves:", page.eval_on_selector_all("#curves .curve", "e=>e.length"),
              "· libraries:", page.eval_on_selector_all(".lib", "e=>e.length"),
              "· query card:", bool(page.eval_on_selector("#qsvg", "e=>e.innerHTML.length")))
        page.screenshot(path="/tmp/ui2_boot.png")

        page.eval_on_selector_all(".lib", f"e=>e.find(x=>x.dataset.id==='{library}').click()")
        print("estimate:", page.inner_text("#estimate"))
        page.click("#run")
        for _ in range(240):
            page.wait_for_timeout(1000)
            if "aligned in" in (page.inner_text("#status") or ""):
                break
            if page.inner_text("#error"):
                break
        print("status:", page.inner_text("#status"), "| error:", page.inner_text("#error"))
        print("cards:", page.eval_on_selector_all(".hit", "e=>e.length"),
              "| head:", page.inner_text("#headstat").replace("\n", " "))
        print("viewer card:", page.inner_text("#vcard").replace("\n", " ")[:90])
        print("structures drawn:",
              page.eval_on_selector_all(".hit svg", "e=>e.filter(s=>s.querySelector('path')).length"))
        page.screenshot(path="/tmp/ui2_hits.png")

        # drag a profile shoulder and check the ranking responds
        before = page.evaluate("RESULTS[0].property_score")
        page.locator("#curves .curve[data-i='1'] svg").scroll_into_view_if_needed()
        page.wait_for_timeout(250)
        box = page.eval_on_selector("#curves .curve[data-i='1'] svg",
                                    "e=>{const r=e.getBoundingClientRect();"
                                    "return {x:r.x,y:r.y,w:r.width,h:r.height}}")
        at = page.evaluate("([x,y])=>{const el=document.elementFromPoint(x,y);"
                           "return el? el.tagName+'/'+(el.closest('.curve')?"
                           "el.closest('.curve').dataset.i:'-') : 'none'}",
                           [box["x"] + box["w"] * 0.72, box["y"] + box["h"] * 0.2])
        print("drag target under cursor:", at)
        page.mouse.move(box["x"] + box["w"] * 0.72, box["y"] + box["h"] * 0.2)
        page.mouse.down()
        page.mouse.move(box["x"] + box["w"] * 0.42, box["y"] + box["h"] * 0.2, steps=8)
        page.mouse.up()
        page.wait_for_timeout(700)
        print(f"clogp curve drag: property score {before:.3f} ->",
              f'{page.evaluate("RESULTS[0].property_score"):.3f}',
              "| profile now:", page.evaluate("JSON.stringify(PROFILE[1])")[:110])

        # trade-off tab
        page.eval_on_selector_all(".tab", "e=>e.find(x=>x.dataset.v==='trade').click()")
        page.wait_for_timeout(900)
        page.mouse.move(900, 700)
        page.wait_for_timeout(400)
        page.screenshot(path="/tmp/ui2_trade.png")
        print("scatter points:", page.evaluate("scatterPoints.length"))

        # R-groups
        page.eval_on_selector_all(".tab", "e=>e.find(x=>x.dataset.v==='rg').click()")
        for _ in range(30):
            page.wait_for_timeout(1000)
            if page.eval_on_selector_all(".rgcard", "e=>e.length"):
                break
        print("rgcards:", page.eval_on_selector_all(".rgcard", "e=>e.length"))
        page.screenshot(path="/tmp/ui2_rg.png")

        # phone
        page.set_viewport_size({"width": 390, "height": 844})
        page.wait_for_timeout(800)
        page.eval_on_selector_all(".tab", "e=>e.find(x=>x.dataset.v==='hits').click()")
        page.wait_for_timeout(500)
        page.screenshot(path="/tmp/ui2_phone.png", full_page=False)

        print("console errors:", msgs[:6])
        browser.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
