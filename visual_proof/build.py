"""Print the standalone interactive edition and check the PDF and README pages."""
import argparse
import base64
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from urllib.parse import urlsplit

import pikepdf
from selenium import webdriver
from selenium.webdriver.common.print_page_options import PrintOptions
from selenium.webdriver.firefox.service import Service

HERE = Path(__file__).resolve().parent
TITLE = "The conic seen through six squares"
URL = "https://github.com/tavisrudd/chordal-conference-reconstruction"
COUNT = 5  # Includes the cover


def print_guide():
    options = webdriver.FirefoxOptions()
    options.add_argument("-headless")
    options.set_preference("intl.accept_languages", "en-US")
    options.set_preference("network.dns.disablePrefetch", True)
    service = Service(shutil.which("geckodriver"))
    with webdriver.Firefox(options=options, service=service) as driver:
        driver.set_window_size(1123, 900)
        driver.get((HERE / "interactive.html").as_uri())
        driver.execute_async_script("document.fonts.ready.then(arguments[0])")
        opts = PrintOptions()
        opts.orientation = "landscape"
        opts.page_width, opts.page_height = 21.0, 29.7  # cm before rotation
        opts.margin_left = opts.margin_right = opts.margin_top = opts.margin_bottom = 0
        opts.shrink_to_fit = False
        opts.background = True
        return base64.b64decode(driver.print_page(opts))


def build(tmp):
    raw = tmp / "print.pdf"
    raw.write_bytes(print_guide())
    pdf = tmp / "guide.pdf"
    with pikepdf.open(raw) as doc:
        # Firefox supplies a wall-clock time. Only retain edition metadata.
        for key in ("/CreationDate", "/ModDate"):
            if key in doc.docinfo:
                del doc.docinfo[key]
        doc.docinfo.Title = TITLE
        doc.docinfo.Author = "Tavis Rudd"
        doc.docinfo.Subject = "Visual companion to " + (HERE.parent / "README.md").read_text().splitlines()[0].lstrip("# ")
        doc.Root.Lang = "en"
        if len(doc.pages) != COUNT:
            raise ValueError(f"Expected {COUNT} pages, got {len(doc.pages)}")
        doc.save(pdf, deterministic_id=True)
    links = subprocess.check_output(["pdfinfo", "-url", pdf], text=True)
    linked = {int(row.split()[0]) for row in links.splitlines() if row.rstrip().endswith(URL)}
    local = any(urlsplit(line.split()[-1]).scheme == "file"
                for line in links.splitlines()[1:] if line.strip())
    if linked != set(range(1, COUNT + 1)) or local:
        raise ValueError(f"Check the repository links on the {COUNT} pages: {linked}")
    subprocess.run(["pdftoppm", "-png", "-r", "180", pdf, tmp / "plate"], check=True)
    images = [f"page-{n}.png" for n in range(1, COUNT + 1)]
    readme = (HERE.parent / "README.md").read_text()
    embeds = re.findall(r"\[!\[[^\]]+\]\(visual_proof/pages/([^)]+)\)\]\(visual_proof/guide.pdf\)", readme)
    if embeds != images or "](visual_proof/interactive.html)" not in readme:
        raise ValueError("Check the interactive link and README page order")
    pages = HERE / "pages"
    extra = [p.name for p in pages.glob("*.png") if p.name not in images]
    if extra:
        raise ValueError(f"Unexpected page images: {extra}")
    outputs = {HERE / pdf.name: pdf}
    for n, image in enumerate(images, 1):
        outputs[pages / image] = tmp / f"plate-{n:0{len(str(COUNT))}d}.png"
    return outputs


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check", "update"))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        outputs = build(Path(work))
        if args.action == "update":
            for target, generated in outputs.items():
                target.parent.mkdir(exist_ok=True)
                shutil.copyfile(generated, target)
        else:
            stale = [target.name for target, generated in outputs.items()
                     if not target.is_file() or target.read_bytes() != generated.read_bytes()]
            if stale:
                raise SystemExit(f"Run make update in visual_proof. Stale files: {stale}")
    print(f"{TITLE} — {COUNT} pages, {args.action} complete")
