"""Optional browser check for the public two-case demo. Requires Playwright."""

import argparse
from pathlib import Path

from playwright.sync_api import sync_playwright


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("page", type=Path)
    parser.add_argument("--chromium")
    parser.add_argument("--capture", type=Path)
    args = parser.parse_args()
    errors = []
    with sync_playwright() as runtime:
        browser = runtime.chromium.launch(executable_path=args.chromium)
        page = browser.new_page(viewport={"width": 1320, "height": 855}, offline=True)
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(args.page.resolve().as_uri())
        canvas = page.locator("canvas")
        check(canvas.count() == 3, "missing fields")
        check(page.locator("#peak").inner_text() == "+1.216 K", "peak change")
        check(page.locator("polyline").count() == 2, "missing residuals")
        check("105.674" in page.locator("#reading").inner_text(), "peak A probe")
        if args.capture:
            page.screenshot(path=args.capture, full_page=True)
        page.locator("#hotB").click()
        check("106.890" in page.locator("#reading").inner_text(), "peak B probe")
        page.locator("#change").click()
        check("-47.316 K" in page.locator("#reading").inner_text(), "largest local change")
        canvas.first.press("ArrowDown")
        check("[12, 7]" in page.locator("#location").inner_text(), "keyboard movement")
        canvas.nth(2).hover(position={"x": 1, "y": 1})
        check("[0, 31]" in page.locator("#location").inner_text(), "lower-left convention")
        markers = page.locator(".frame i").evaluate_all("ms => ms.map(m => m.style.cssText)")
        check(len(markers) == 3 and len(set(markers)) == 1, "linked markers")
        page.set_viewport_size({"width": 360, "height": 800})
        check(page.evaluate("document.documentElement.scrollWidth") <= 360, "mobile overflow")
        check(not errors, str(errors))
        print(f"PCB comparison passed on Chromium {browser.version}")
        browser.close()


if __name__ == "__main__":
    main()
