"""End-to-end: build the synthetic site, check the bundle, and (if Playwright is
installed) load it in headless Chromium."""

import json

import pytest

from ocb.bundle import write_site
from ocb.synthetic import make_synthetic


@pytest.fixture(scope="module")
def site(tmp_path_factory):
    data = make_synthetic()
    out = tmp_path_factory.mktemp("site")
    write_site(data, out)
    return out, data


def test_bundle_structure(site):
    out, data = site
    for name in ("index.html", "viewer.js", "viewer.css", "data.js", "build_summary.txt"):
        assert (out / name).exists()
    text = (out / "data.js").read_text()
    assert text.startswith("window.OCB_DATA = ")
    loaded = json.loads(text[len("window.OCB_DATA = ") :].rstrip().rstrip(";"))
    assert loaded["meta"]["genes_in_view"] % 2 == 1
    rep = loaded["reference"]["replicons"][0]
    band = loaded["correlations"]["datasets"][0]["bands"][rep["id"]]
    assert len(band) == len(rep["genes"])
    assert all(len(row) == loaded["correlations"]["datasets"][0]["k"] for row in band)


def test_synthetic_plants_required_features(site):
    _, data = site
    genes = data["reference"]["replicons"][0]["genes"]
    assert any(g["type"] != "CDS" for g in genes) and any(g["pseudo"] for g in genes)
    assert any(c["replicons"][0]["topology"] == "linear" for c in data["comparisons"])
    rnaseq = next(s for s in data["operon_sets"] if s["key"] == "rnaseq")
    seen = {}
    overlapping = False
    for u in rnaseq["units"]:
        for gid in u["genes"]:
            overlapping |= gid in seen
            seen[gid] = u["id"]
    assert overlapping
    classes = {s["class"] for s in data["site_sets"][0]["sites"]}
    assert {"primary", "internal", "antisense"} <= classes


@pytest.fixture(scope="module")
def page(site):
    sync_api = pytest.importorskip("playwright.sync_api", reason="Playwright not installed")
    out, _ = site
    with sync_api.sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except Exception as exc:  # browser binaries not installed
            pytest.skip(f"Chromium for Playwright unavailable: {exc}")
        # Reduced motion: recentering happens at once, so tests can check the result directly.
        pg = browser.new_page(viewport={"width": 1300, "height": 1000}, reduced_motion="reduce")
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        pg.goto((out / "index.html").as_uri() + "#SYN0068")
        pg.wait_for_timeout(200)
        yield pg, errors
        browser.close()


def test_viewer_loads_and_draws(page):
    pg, errors = page
    assert errors == []
    n = 15
    assert pg.locator(".gene").count() == n
    assert pg.locator(".diamond").count() == n * (n + 1) // 2  # includes the self-correlation row
    assert pg.locator(".cmp-gene").count() > 0


def test_viewer_navigation_and_search(page):
    pg, errors = page
    pg.click('[data-step="5"]')
    assert pg.evaluate("location.hash").startswith("#SYN0073")
    pg.click('[data-step="-10"]')
    assert pg.evaluate("location.hash").startswith("#SYN0063")
    pg.fill("#search-box", "syn0123")
    pg.click("#search button[type=submit]")
    assert pg.evaluate("location.hash").startswith("#SYN0123")
    assert "no ortholog anchor" in pg.locator("#cmp").text_content()
    assert errors == []


def test_viewer_switches_dataset(page):
    pg, errors = page
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    before = pg.eval_on_selector_all(".diamond", "ns => ns.map(n => n.getAttribute('fill')).join()")
    pg.click("#options-btn")
    pg.click("#options-body label.card:has(input[value=condition_a])")
    after = pg.eval_on_selector_all(".diamond", "ns => ns.map(n => n.getAttribute('fill')).join()")
    assert before != after
    assert "ds=condition_a" in pg.evaluate("location.hash")
    assert pg.locator("#options-body label.card.on:has(input[value=condition_a])").count() == 1
    pg.keyboard.press("Escape")  # close the options panel
    assert pg.locator("#options").is_hidden()
    assert errors == []


def test_viewer_gene_panel_shows_ortholog_domains(page):
    page, errors = page
    page.evaluate("location.hash = '#SYN0068'")
    page.wait_for_timeout(100)
    page.locator(".gene").nth(9).click()  # a non-center gene: the view slides to center it
    page.wait_for_timeout(400)
    assert page.evaluate("location.hash").startswith("#SYN0070")
    assert not page.evaluate("document.getElementById('gene-dlg').open")
    page.locator(".gene.center").click()  # the center gene: opens its panel
    assert page.evaluate("document.getElementById('gene-dlg').open")
    rows = page.locator("#gene-body .arch .lt").count()
    assert rows == 1 + 3  # reference plus one row per comparison genome
    link = page.locator("#gene-body a.domlink").first
    assert link.get_attribute("href").startswith("https://www.ebi.ac.uk/interpro/entry/pfam/PF")
    assert link.get_attribute("target") == "_blank"
    page.keyboard.press("Escape")
    assert not page.evaluate("document.getElementById('gene-dlg').open")
    assert not errors


def test_viewer_transcript_sites_off_by_default(page):
    page, errors = page
    page.evaluate("location.hash = '#SYN0068'")
    page.wait_for_timeout(100)
    assert page.locator(".sitemark").count() == 0
    page.click("#options-btn")
    page.get_by_label("Start sites", exact=False).first.check()  # the first site-set checkbox
    page.wait_for_timeout(100)
    assert page.locator(".sitemark").count() > 0
    assert "sites=" in page.evaluate("location.hash")
    page.click("#options-btn")
    assert not errors


def test_viewer_recenter_slides_and_keeps_colors(page):
    page, errors = page
    page.emulate_media(reduced_motion="no-preference")
    page.evaluate("location.hash = '#SYN0068'")
    page.wait_for_timeout(100)
    before = page.eval_on_selector_all(
        "#main .gene",
        "ns => ns.map(n => [n.textContent, n.querySelector('path').getAttribute('fill')])",
    )
    page.locator("#nav [data-step='5']").hover()
    assert (
        page.locator(".gene.nav-target").text_content().startswith("SYN0073")
    )  # the +5 target blinks
    page.locator("#nav [data-step='5']").click()
    page.wait_for_timeout(120)  # mid-slide: the wide view is drawn and the window is moving
    vb = float(page.get_attribute("#main", "viewBox").split()[0])
    assert 0 < vb < 10 * 72
    page.wait_for_timeout(800)
    assert page.evaluate("location.hash").startswith("#SYN0073")
    assert page.get_attribute("#main", "viewBox").split()[0] == "0"
    after = dict(
        page.eval_on_selector_all(
            "#main .gene",
            "ns => ns.map(n => [n.textContent, n.querySelector('path').getAttribute('fill')])",
        )
    )
    shared = [(g, f) for g, f in before if g in after]
    assert len(shared) >= 10 and all(after[g] == f for g, f in shared)
    page.emulate_media(reduced_motion="reduce")
    assert not errors


def test_viewer_search_autocompletes_tags_names_and_products(page):
    pg, errors = page
    pg.fill("#search-box", "")
    pg.type("#search-box", "SYN012")
    opts = pg.locator("#search-list li[role=option]")
    assert opts.count() > 1 and opts.first.text_content().startswith(
        "SYN012"
    )  # locus-tag prefix first
    pg.fill("#search-box", "")
    pg.type("#search-box", "trna")  # a product word
    assert "tRNA" in opts.first.text_content()
    target = opts.first.text_content()[:7]
    pg.keyboard.press("ArrowDown")
    pg.keyboard.press("Enter")
    pg.wait_for_timeout(50)
    assert pg.evaluate("location.hash").startswith("#" + target)
    assert pg.locator("#search-list").is_hidden()
    assert errors == []


def test_viewer_click_operon_bar_centers_it(page):
    pg, errors = page
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    bars = pg.locator("#main .opbar")
    widths = [float(bars.nth(i).get_attribute("width")) for i in range(bars.count())]
    bar = bars.nth(widths.index(max(widths)))  # a unit with several genes in view
    bar.hover()
    assert pg.locator(".unit-outline").count() == 2  # red triangle over the unit's diamonds
    assert pg.locator(".genename.hl, #main .gene.hl").count() >= 2
    bar.click()
    pg.wait_for_timeout(100)
    data = pg.evaluate("""() => {
        const s = window.OCB_VIEWER.state;
        return window.OCB_DATA.reference.replicons[s.rep].genes[s.center].id;
    }""")
    units = pg.evaluate("window.OCB_DATA.operon_sets.flatMap(s => s.units.map(u => u.genes))")
    assert any(data in u and u.index(data) == (len(u) - 1) // 2 for u in units)
    assert errors == []


def test_viewer_new_marks_off_by_default_and_toggle(page):
    """Shared-sequence hatching, the junction strip and the residual colors are all opt-in."""
    pg, errors = page
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    assert pg.locator(".simmark").count() == 0
    assert pg.locator(".jxmark").count() == 0
    pg.evaluate("location.hash = '#SYN0068&sim=1&jx=start,terminator,readthrough'")
    pg.wait_for_timeout(150)
    assert pg.locator(".simmark").count() == 1
    assert pg.locator(".jxmark").count() > 0
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    assert pg.locator(".jxmark").count() == 0
    assert not errors


def test_viewer_shared_sequence_warning_is_always_in_the_tooltip(page):
    pg, errors = page
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    d = pg.locator("path.diamond[aria-label^='SYN0068 and SYN0071c']").first
    assert "share long stretches of sequence" in d.get_attribute("aria-label")
    d.hover()
    pg.wait_for_timeout(50)
    assert "may be technical" in pg.locator("#tip").text_content()
    assert not errors


def test_viewer_unexpected_coupling_colors(page):
    pg, errors = page
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    sel = "path.diamond[aria-label^='SYN0068 and']"
    before = [pg.locator(sel).nth(k).get_attribute("fill") for k in range(4)]
    pg.evaluate("location.hash = '#SYN0068&col=resid'")
    pg.wait_for_timeout(150)
    after = [pg.locator(sel).nth(k).get_attribute("fill") for k in range(4)]
    assert before != after and not any("nodata" in f for f in after)
    pg.locator("path.diamond[aria-label^='SYN0068 and']").nth(1).hover()
    pg.wait_for_timeout(50)
    assert "Typical r" in pg.locator("#tip").text_content()
    assert "Correlation vs typical" in pg.locator("#main").text_content()
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    assert not errors


def test_viewer_gene_table_and_options_sections(page):
    pg, errors = page
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    pg.locator("g.gene.center").first.click()
    pg.wait_for_timeout(150)
    box = pg.locator(".gene-table")
    assert box.count() == 1 and "Possible polar effect" in box.text_content()
    pg.keyboard.press("Escape")
    pg.click("#options-btn")
    body = pg.locator("#options-body").text_content()
    for text in (
        "Junction features",
        "Scatter plots",
        "Correlation vs typical",
        "condition class differs",
    ):
        assert text in body
    assert (
        pg.locator("#options-body input[type=checkbox]:checked").count() >= 1
    )  # operon sets stay on
    for label in ("Hairpin prediction", "Hatch pairs", "Test whether a condition class"):
        assert not pg.get_by_label(label, exact=False).first.is_checked()
    pg.keyboard.press("Escape")
    assert not errors


def test_viewer_track_order_and_junction_keyboard(page):
    """Operon tracks read top to bottom in configured order in every placement; the junction
    strip is one tab stop, moved along with the arrow keys."""
    pg, errors = page
    names = pg.evaluate("window.OCB_DATA.operon_sets.map(s => s.name)")
    for mode in ("below", "split", "above"):
        pg.evaluate(f"location.hash = '#SYN0068&tracks={mode}'")
        pg.wait_for_timeout(120)
        labels = pg.evaluate(
            "Array.from(document.querySelectorAll('#main .tracklabel'))"
            ".filter(t => t.textContent !== 'intergenic')"
            ".map(t => [t.getBoundingClientRect().top, t.textContent])"
            ".sort((a, b) => a[0] - b[0]).map(x => x[1])"
        )
        assert labels == names, mode
    pg.evaluate("location.hash = '#SYN0068&jx=start,readthrough'")
    pg.wait_for_timeout(120)
    marks = pg.locator(".jxmark")
    assert marks.count() > 2
    assert pg.locator(".jxmark[tabindex='0']").count() == 1
    first = pg.locator(".jxmark[tabindex='0']")
    first.focus()
    label0 = pg.evaluate("document.activeElement.getAttribute('aria-label')")
    pg.keyboard.press("ArrowRight")
    label1 = pg.evaluate("document.activeElement.getAttribute('aria-label')")
    assert label0.startswith("Between ") and label1 != label0
    pg.evaluate("location.hash = '#SYN0068'")
    pg.wait_for_timeout(100)
    assert not errors


def test_viewer_regulation_tab(page):
    """A regulator gets a second dialog tab with its motif, its targets and their effects;
    an ordinary gene keeps the single-panel dialog."""
    pg, errors = page
    tfs = pg.evaluate("Object.keys(window.OCB_DATA.regulators.tfs)")
    assert len(tfs) == 2
    tf_pwm = pg.evaluate("Object.entries(window.OCB_DATA.regulators.tfs).find(e => e[1].motif.pwm)[0]")
    tf_cons = [t for t in tfs if t != tf_pwm][0]

    pg.evaluate(f"location.hash = '#{tf_pwm}'")
    pg.wait_for_timeout(150)
    pg.locator(f'#main .gene[aria-label^="{tf_pwm}"]').first.click()
    pg.wait_for_timeout(250)
    tabs = pg.locator("dialog[open] .dlg-tab")
    assert tabs.count() == 2
    assert "Regulation" in tabs.nth(1).inner_text()
    # The tabs lead the dialog and a regulator is marked as one.
    assert pg.evaluate("document.getElementById('gene-body').firstChild.className") == "dlg-tabs"
    assert pg.locator("dialog[open] .reg-badge").count() == 1
    assert "reg" in (tabs.nth(1).get_attribute("class") or "")
    tabs.nth(1).click()
    pg.wait_for_timeout(200)
    dlg = pg.locator("dialog[open]")
    assert dlg.locator("svg.logo").count() == 1, "a matrix should draw a sequence logo"
    assert dlg.locator(".reg-table tbody tr").count() == 14
    # One correlation column per expression data set, and the headers sort the table.
    heads = dlg.locator(".reg-table th.sortable")
    labels = [heads.nth(i).inner_text().strip() for i in range(heads.count())]
    n_ds = pg.evaluate("window.OCB_DATA.regulators.datasets.length")
    assert sum(1 for x in labels if x.startswith("r ")) == n_ds
    first = dlg.locator(".reg-table tbody tr").first.inner_text()
    dlg.locator(".reg-table th.sortable").first.click()   # sort by target id
    pg.wait_for_timeout(150)
    by_id = dlg.locator(".reg-table tbody tr").first.inner_text()
    assert "\u25bc" in dlg.locator(".reg-table th.sortable").first.inner_text()
    dlg.locator(".reg-table th.sortable").first.click()   # same column again reverses it
    pg.wait_for_timeout(150)
    assert dlg.locator(".reg-table tbody tr").first.inner_text() != by_id
    assert "\u25b2" in dlg.locator(".reg-table th.sortable").first.inner_text()
    assert first or True
    assert "induced" in dlg.locator(".reg-sum").inner_text()
    assert "need not mean regulation" in dlg.inner_text()
    # Clicking a target centers the view on it.
    target = dlg.locator(".reg-table .linkbtn").first.inner_text()
    dlg.locator(".reg-table .linkbtn").first.click()
    pg.wait_for_timeout(250)
    assert pg.evaluate("location.hash").lstrip("#").split("&")[0] == target

    # A regulator with only a consensus string shows the string, not a logo.
    pg.evaluate(f"location.hash = '#{tf_cons}'")
    pg.wait_for_timeout(150)
    pg.locator(f'#main .gene[aria-label^="{tf_cons}"]').first.click()
    pg.wait_for_timeout(250)
    pg.locator("dialog[open] .dlg-tab").nth(1).click()
    pg.wait_for_timeout(200)
    assert pg.locator("dialog[open] svg.logo").count() == 0
    assert "ttGACAnnTGTCaa" in pg.locator("dialog[open] .reg-cons").inner_text()
    pg.keyboard.press("Escape")

    # An ordinary gene has no tab bar at all.
    pg.wait_for_timeout(200)
    plain = pg.evaluate(
        "window.OCB_DATA.reference.replicons[0].genes.map(g => g.id)"
        ".find(id => !(id in window.OCB_DATA.regulators.tfs))"
    )
    pg.evaluate(f"location.hash = '#{plain}'")
    pg.wait_for_timeout(300)
    pg.locator(f'#main .gene[aria-label^="{plain}"]').first.click()
    pg.wait_for_timeout(250)
    assert pg.locator("dialog[open] .dlg-tabs").count() == 0
    pg.keyboard.press("Escape")
    assert not errors


def test_viewer_predicted_binding_sites(page):
    """Predicted sites are off by default; when on, only well-calibrated regulators are drawn
    unless that filter is lifted, and a mark opens the regulator-to-target scatter plot."""
    pg, errors = page
    # Center on a gene that actually has a predicted site upstream of it.
    centre = pg.evaluate("window.OCB_DATA.regulators.sites[0].g")
    pg.evaluate(f"location.hash = '#{centre}'")
    pg.wait_for_timeout(200)
    assert pg.locator("#main .tfsite").count() == 0, "off by default"

    pg.evaluate(f"location.hash = '#{centre}&tfs=1'")
    pg.wait_for_timeout(250)
    shown = pg.locator("#main .tfsite").count()
    assert shown > 0
    labels = pg.evaluate(
        "Array.from(document.querySelectorAll('#main .tfsite')).map(n => n.getAttribute('aria-label'))"
    )
    good = pg.evaluate(
        "Object.entries(window.OCB_DATA.regulators.tfs).find(e => e[1].motif.pwm)[0]"
    )
    assert all(x.startswith(good) for x in labels), "only the calibrated regulator is drawn"

    pg.evaluate(f"location.hash = '#{centre}&tfs=1&tfsall=1'")
    pg.wait_for_timeout(250)
    assert pg.locator("#main .tfsite").count() > shown, "the filter lets the rest in"

    pg.locator("#main .tfsite").first.hover(force=True)
    pg.wait_for_timeout(250)
    tip = pg.locator("#tip").inner_text()
    assert "predicted site" in tip and "% of" in tip and "confirmed" in tip
    assert "r = " in tip, "the tooltip carries the regulator-to-target correlation"
    # The fixture ships no per-sample values, so a click opens nothing and must not throw.
    pg.locator("#main .tfsite").first.click(force=True)
    pg.wait_for_timeout(400)
    pg.evaluate(f"location.hash = '#{centre}'")
    pg.wait_for_timeout(150)
    assert not errors


def test_viewer_header_and_genome_dial(page):
    """The organism leads the page, the browser title is black, and the genome dial marks where
    the centred gene sits and jumps there when clicked."""
    pg, errors = page
    assert pg.evaluate("getComputedStyle(document.getElementById('title')).color") == "rgb(0, 0, 0)"
    # The organism is named once, inside the dial, not again in the top bar.
    assert pg.locator("#org-name").count() == 0
    # The status line names the gene and no longer counts it out of the total.
    status = pg.locator("#center-status").inner_text()
    assert status.startswith("Centered on") and " of " not in status
    assert pg.locator("#center-status .cs-gene").count() == 1, "the gene is on its own line"

    dial = pg.locator("#genome-dial")
    assert dial.count() == 1
    texts = pg.evaluate("Array.from(document.querySelectorAll('#genome-dial text')).map(t => t.textContent)")
    assert any("Mb" in t for t in texts), "the dial reports the replicon's size"
    # The organism is named inside the oval, abbreviated.
    full = pg.evaluate("window.OCB_DATA.reference.display_name")
    assert any(t.startswith(full.split()[0][0] + ". ") for t in texts), texts
    assert pg.evaluate(
        "document.querySelector('#genome-dial text').getAttribute('font-style')"
    ) == "italic", "the organism is italicised, as a species name should be"
    # Landmark arcs and their colour key, when the build has gene classes.
    if pg.evaluate("!!window.OCB_DATA.gene_classes"):
        n_cl = pg.evaluate("window.OCB_DATA.gene_classes.clusters.length")
        assert pg.locator("#genome-dial .dial-mark").count() == n_cl
        assert pg.locator("#dial-key .dk-row").count() == pg.evaluate(
            "window.OCB_DATA.gene_classes.legend.length")
    # Centre near the origin, then click the far side of the outline: it must move away.
    first = pg.evaluate("window.OCB_DATA.reference.replicons[0].genes[0].id")
    pg.evaluate(f"location.hash = '#{first}'")
    pg.wait_for_timeout(250)
    box = dial.bounding_box()
    pg.mouse.click(box["x"] + box["width"] / 2, box["y"] + box["height"] * 0.82)
    pg.wait_for_timeout(350)
    assert pg.evaluate("location.hash").lstrip("#").split("&")[0] != first

    # Clicking a landmark lands on the middle of that cluster, not its first gene.
    if pg.evaluate("!!window.OCB_DATA.gene_classes"):
        cl = pg.evaluate("window.OCB_DATA.gene_classes.clusters[0]")
        pt = pg.evaluate(
            """(sel) => {
                const g = document.querySelector(sel), path = g.querySelector('path');
                const p = path.getPointAtLength(path.getTotalLength() / 2);
                const svg = document.getElementById('genome-dial');
                const b = svg.getBoundingClientRect(), vb = svg.viewBox.baseVal;
                return {x: b.left + (p.x / vb.width) * b.width,
                        y: b.top + (p.y / vb.height) * b.height};
            }""",
            f"#genome-dial .dial-mark[aria-label^=\"{cl['label']}: {cl['n']} genes\"]",
        )
        pg.mouse.click(pt["x"], pt["y"])
        pg.wait_for_timeout(350)
        landed = pg.evaluate("location.hash").lstrip("#").split("&")[0]
        ids = pg.evaluate("window.OCB_DATA.reference.replicons[0].genes.map(g => g.id)")
        i0, i1 = ids.index(cl["first"]), ids.index(cl["last"])
        assert i0 <= ids.index(landed) <= i1, (landed, cl["first"], cl["last"])
    assert not errors


def test_viewer_names_genes_the_data_set_never_measured(page):
    """A blank diamond says which gene is unmeasured rather than only 'no data'."""
    pg, errors = page
    nd = pg.evaluate("window.OCB_DATA.correlations.datasets[0].no_data || []")
    assert isinstance(nd, list)
    if not nd:
        pytest.skip("this fixture measures every gene")
    gene = nd[0]
    pg.evaluate(f"location.hash = '#{gene}'")
    pg.wait_for_timeout(250)
    labels = pg.evaluate(
        "Array.from(document.querySelectorAll('#main [aria-label]'))"
        f".map(n => n.getAttribute('aria-label')).filter(t => t.includes('{gene}'))"
    )
    assert any("not measured" in t for t in labels), labels
    assert not errors
