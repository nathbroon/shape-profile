"""Exercise the app in an iPhone-sized, touch-only profile: boot, run, tap a
hit, drag a profile curve with a finger, and check that the page still
scrolls. Chromium emulation — it catches layout and touch problems, not
WebKit-engine bugs."""

import sys
from playwright.sync_api import sync_playwright

URL = "http://127.0.0.1:8899/"


def main() -> int:
    with sync_playwright() as p:
        browser = p.chromium.launch(args=["--no-sandbox", "--use-gl=swiftshader",
                                          "--enable-unsafe-swiftshader"])
        ctx = browser.new_context(
            viewport={"width": 393, "height": 852},
            device_scale_factor=3,
            is_mobile=True,
            has_touch=True,
            user_agent=("Mozilla/5.0 (iPhone; CPU iPhone OS 17_5 like Mac OS X) "
                        "AppleWebKit/605.1.15 (KHTML, like Gecko) Version/17.5 Mobile/15E148 "
                        "Safari/604.1"),
        )
        page = ctx.new_page()
        msgs = []
        page.on("console", lambda m: msgs.append(f"{m.type}: {m.text[:160]}")
                if m.type == "error" else None)
        page.on("pageerror", lambda e: msgs.append(f"pageerror: {str(e)[:160]}"))

        page.goto(URL, wait_until="domcontentloaded")
        page.wait_for_selector("#boot", state="detached", timeout=180000)
        print("booted · workers:", page.evaluate("workerCount()"))
        print("body scrollHeight:", page.evaluate("document.body.scrollHeight"),
              "· innerHeight:", page.evaluate("window.innerHeight"))
        page.screenshot(path="/tmp/ph_1_top.png")

        # can the page be scrolled by dragging over the profile curves?
        page.evaluate("window.scrollTo(0, 0)")
        curve = page.locator("#curves .curve").first
        curve.scroll_into_view_if_needed()
        y0 = page.evaluate("window.scrollY")
        box = curve.bounding_box()
        page.touchscreen.tap(box["x"] + box["width"] / 2, box["y"] + box["height"] / 2)
        page.mouse.move(box["x"] + box["width"] / 2, box["y"] + box["height"] / 2)
        page.mouse.wheel(0, 400)
        page.wait_for_timeout(400)
        print(f"scroll over a curve: {y0} -> {page.evaluate('window.scrollY')}")

        # run
        page.locator("#run").scroll_into_view_if_needed()
        page.locator("#run").tap()
        for _ in range(180):
            page.wait_for_timeout(1000)
            if "aligned in" in (page.inner_text("#status") or ""):
                break
            if page.inner_text("#error"):
                break
        print("status:", page.inner_text("#status"), "| error:", page.inner_text("#error"))
        print("scroll position after run:", page.evaluate("window.scrollY"))
        print("cards:", page.eval_on_selector_all(".hit", "e=>e.length"))
        page.screenshot(path="/tmp/ph_2_afterrun.png")

        # tap a hit card
        cards = page.locator(".hit")
        if cards.count() > 1:
            cards.nth(1).scroll_into_view_if_needed()
            cards.nth(1).tap()
            page.wait_for_timeout(600)
            print("selected:", page.inner_text("#vcard").replace("\n", " ")[:60])
        page.screenshot(path="/tmp/ph_3_hits.png")

        # drag a curve shoulder with touch
        curve = page.locator("#curves .curve[data-i='0'] svg")
        curve.scroll_into_view_if_needed()
        page.wait_for_timeout(200)
        b = curve.bounding_box()
        before = page.evaluate("JSON.stringify(PROFILE[0])")
        page.touchscreen.tap(b["x"] + b["width"] * 0.6, b["y"] + b["height"] * 0.2)
        page.wait_for_timeout(200)
        page.mouse.move(b["x"] + b["width"] * 0.6, b["y"] + b["height"] * 0.2)
        page.mouse.down()
        page.mouse.move(b["x"] + b["width"] * 0.35, b["y"] + b["height"] * 0.2, steps=6)
        page.mouse.up()
        page.wait_for_timeout(500)
        after = page.evaluate("JSON.stringify(PROFILE[0])")
        print("curve drag changed profile:", before != after)

        # tabs and the trade-off canvas
        page.eval_on_selector_all(".tab", "e=>e.find(x=>x.dataset.v==='trade').click()")
        page.wait_for_timeout(900)
        print("scatter box:", page.eval_on_selector("#scatter",
              "e=>{const r=e.getBoundingClientRect();return [Math.round(r.width),Math.round(r.height)]}"),
              "· points:", page.evaluate("scatterPoints.length"))
        page.screenshot(path="/tmp/ph_4_trade.png")

        page.eval_on_selector_all(".tab", "e=>e.find(x=>x.dataset.v==='rg').click()")
        for _ in range(30):
            page.wait_for_timeout(1000)
            if page.eval_on_selector_all(".rgcard", "e=>e.length"):
                break
        print("rgcards:", page.eval_on_selector_all(".rgcard", "e=>e.length"))
        page.screenshot(path="/tmp/ph_5_rg.png")

        print("overflowing elements:", page.evaluate(
            "[...document.querySelectorAll('*')].filter(e=>e.scrollWidth>document.documentElement"
            ".clientWidth+2).slice(0,6).map(e=>e.tagName+'.'+(e.className||'').toString().slice(0,24))"))
        print("console:", msgs[:8])
        browser.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
