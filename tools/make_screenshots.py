"""Capture the product screenshots used by the install prompt, the README and
the social card, at the sizes those places expect.

    python -m http.server 8899 &
    python tools/make_screenshots.py
"""

from __future__ import annotations

from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parent.parent
SHOTS = ROOT / "assets" / "screenshots"
DOCS = ROOT / "docs"
URL = "http://127.0.0.1:8899/"
QUERY = "O=S(=O)(Nc1cccs1)c1ccc(Oc2ccccc2-c2ccccc2)c(C#N)c1"


def run_search(page, library: str) -> None:
    page.eval_on_selector_all(".lib", f"e=>e.find(x=>x.dataset.id==='{library}').click()")
    page.fill("#query", QUERY)
    page.wait_for_timeout(500)
    page.click("#run")
    for _ in range(300):
        page.wait_for_timeout(1000)
        if "aligned in" in (page.inner_text("#status") or ""):
            break


def tab(page, name: str) -> None:
    page.eval_on_selector_all(".tab", f"e=>e.find(x=>x.dataset.v==='{name}').click()")


def main() -> int:
    SHOTS.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as p:
        browser = p.chromium.launch(args=["--no-sandbox", "--use-gl=swiftshader",
                                          "--enable-unsafe-swiftshader"])

        # wide: the sizes Chrome's install prompt and most READMEs want
        page = browser.new_page(viewport={"width": 1280, "height": 800},
                                device_scale_factor=2)
        page.goto(URL, wait_until="domcontentloaded")
        page.wait_for_selector("#boot", state="detached", timeout=180000)
        page.screenshot(path=str(SHOTS / "wide-firstrun.png"))

        run_search(page, "chembl_series_1017")
        page.wait_for_timeout(1500)
        page.screenshot(path=str(SHOTS / "wide-hits.png"))

        tab(page, "trade")
        page.wait_for_timeout(1200)
        page.screenshot(path=str(SHOTS / "wide-tradeoff.png"))

        tab(page, "rg")
        for _ in range(40):
            page.wait_for_timeout(1000)
            if page.eval_on_selector_all(".rgcard", "e=>e.length"):
                break
        page.wait_for_timeout(800)
        page.screenshot(path=str(SHOTS / "wide-rgroups.png"))
        page.close()

        # narrow: the phone layout
        ctx = browser.new_context(viewport={"width": 390, "height": 844},
                                  device_scale_factor=3, is_mobile=True, has_touch=True)
        phone = ctx.new_page()
        phone.goto(URL, wait_until="domcontentloaded")
        phone.wait_for_selector("#boot", state="detached", timeout=180000)
        run_search(phone, "cdk2_fragments")
        phone.wait_for_timeout(1500)
        phone.screenshot(path=str(SHOTS / "narrow-hits.png"))
        browser.close()

    from PIL import Image

    # the README keeps the 2x captures; the manifest wants the exact sizes it
    # declares, so those copies are scaled back down
    for src, dst in (("wide-hits.png", "web-hits.png"),
                     ("wide-tradeoff.png", "web-tradeoff.png"),
                     ("wide-rgroups.png", "web-rgroups.png"),
                     ("wide-firstrun.png", "web-firstrun.png"),
                     ("narrow-hits.png", "web-phone.png")):
        (DOCS / dst).write_bytes((SHOTS / src).read_bytes())

    for path in SHOTS.glob("*.png"):
        target = (390, 844) if path.name.startswith("narrow") else (1280, 800)
        img = Image.open(path)
        if img.size != target:
            img.resize(target, Image.LANCZOS).save(path)
    for path in sorted(SHOTS.iterdir()):
        print(f"{path.name}: {Image.open(path).size}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
