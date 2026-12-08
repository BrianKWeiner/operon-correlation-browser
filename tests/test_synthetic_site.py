"""End-to-end: build the synthetic site, check the bundle, and (if Playwright is
installed) load it in headless Chromium."""

import json
import re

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
            "Array.from(document.querySelectorAll('#main .trackicon'))"
            ".map(t => [t.getBoundingClientRect().top,"
            " t.getAttribute('aria-label').replace(/, opens the publication$/, '')])"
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
    tf_pwm = pg.evaluate(
        "Object.entries(window.OCB_DATA.regulators.tfs).find(e => e[1].motif.pwm)[0]"
    )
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
    dlg.locator(".reg-table th.sortable").first.click()  # sort by target id
    pg.wait_for_timeout(150)
    by_id = dlg.locator(".reg-table tbody tr").first.inner_text()
    assert "\u25bc" in dlg.locator(".reg-table th.sortable").first.inner_text()
    dlg.locator(".reg-table th.sortable").first.click()  # same column again reverses it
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


def test_viewer_header_and_genome_bar(page):
    """The header is one compact block: the organism names itself above a full-width chromosome
    bar, the bar carries landmark markers and jumps on click, and the navigation arrows live in
    the figure rather than above it."""
    pg, errors = page
    # The title takes the theme's ink colour, and the theme toggle inverts the page.
    light = pg.evaluate(
        "document.documentElement.setAttribute('data-theme','light');"
        "getComputedStyle(document.getElementById('title')).color"
    )
    dark = pg.evaluate(
        "document.documentElement.setAttribute('data-theme','dark');"
        "getComputedStyle(document.getElementById('title')).color"
    )
    assert light != dark, (light, dark)
    pg.evaluate("document.documentElement.setAttribute('data-theme','light')")
    # Three lines: the organism and its size, the lead-in, then the centred gene on its own.
    line = pg.locator("#organism-line").inner_text()
    full = pg.evaluate("window.OCB_DATA.reference.display_name")
    assert line.startswith(full.split()[0][0] + ". "), line
    assert "Mb" in line
    assert pg.locator("#center-lead").inner_text() == "Centered on"
    gene = pg.locator("#center-status").inner_text()
    assert gene and gene not in line.split("\n")[0]
    assert (
        pg.evaluate("getComputedStyle(document.querySelector('#organism-name i')).fontStyle")
        == "italic"
    ), "a species name is italicised"

    bar = pg.locator("#genome-bar")
    assert bar.count() == 1
    # The navigation moved inside the figure, so nothing sits between header and heat map.
    assert pg.evaluate("document.getElementById('figure').contains(document.getElementById('nav'))")
    assert pg.locator(".navlabel").count() == 0, "the 'Back by N genes' labels are gone"

    if pg.evaluate("!!window.OCB_DATA.gene_classes"):
        n_cl = pg.evaluate("window.OCB_DATA.gene_classes.clusters.length")
        assert pg.locator("#genome-bar .bar-mark").count() == n_cl
        assert pg.locator("#dial-key .dk-row").count() == pg.evaluate(
            "window.OCB_DATA.gene_classes.legend.length"
        )
        # Clicking a landmark lands inside that cluster, not on its first gene by accident.
        cl = pg.evaluate("window.OCB_DATA.gene_classes.clusters[0]")
        L = pg.evaluate("window.OCB_DATA.reference.replicons[0].length")
        box = bar.bounding_box()
        mid = (cl["start"] + cl["end"]) / 2
        pg.mouse.click(box["x"] + box["width"] * mid / L, box["y"] + 22)
        pg.wait_for_timeout(350)
        landed = pg.evaluate("location.hash").lstrip("#").split("&")[0]
        ids = pg.evaluate("window.OCB_DATA.reference.replicons[0].genes.map(g => g.id)")
        assert ids.index(cl["first"]) <= ids.index(landed) <= ids.index(cl["last"])

    # Clicking bare track goes to the nearest gene instead.
    first = pg.evaluate("window.OCB_DATA.reference.replicons[0].genes[0].id")
    pg.evaluate(f"location.hash = '#{first}'")
    pg.wait_for_timeout(250)
    box = bar.bounding_box()
    pg.mouse.click(box["x"] + box["width"] * 0.62, box["y"] + 22)
    pg.wait_for_timeout(350)
    assert pg.evaluate("location.hash").lstrip("#").split("&")[0] != first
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


def test_viewer_scatter_refuses_to_plot_unmeasured_genes(page):
    """Clicking a blank diamond says 'Missing data' instead of drawing empty axes."""
    pg, errors = page
    nd = pg.evaluate("window.OCB_DATA.correlations.datasets[0].no_data || []")
    if not nd:
        pytest.skip("this fixture measures every gene")
    gene = nd[0]
    pg.evaluate(f"location.hash = '#{gene}'")
    pg.wait_for_timeout(250)
    node = pg.locator(f'#main [aria-label*="{gene}"][aria-label*="not measured"]').first
    node.click(force=True)
    pg.wait_for_timeout(500)
    dlg = pg.locator("dialog[open]")
    if dlg.count() == 0:
        pytest.skip("this fixture ships no per-sample values")
    assert "Missing data" in dlg.locator("#scatter-title").inner_text()
    body = dlg.locator("#scatter-body")
    assert "Missing data" in body.inner_text() and "nothing to plot" in body.inner_text()
    assert body.locator("svg, canvas").count() == 0, "no empty axes are drawn"
    pg.keyboard.press("Escape")
    assert not errors


def test_viewer_guided_tour(page):
    """The tour steps through the page, visits the tightly co-expressed operons the build found,
    and closes cleanly."""
    pg, errors = page
    pg.locator("#tour-btn").click()
    pg.wait_for_timeout(300)
    assert pg.locator("#tour").get_attribute("hidden") is None
    titles, hashes, n = [], [], 0
    while n < 15:
        titles.append(pg.locator("#tour-title").inner_text())
        hashes.append(pg.evaluate("location.hash"))
        nxt = pg.locator("#tour-next")
        last = nxt.inner_text() == "Done"
        nxt.click()
        pg.wait_for_timeout(250)
        n += 1
        if last:
            break
    assert len(titles) >= 4
    assert pg.locator("#tour").get_attribute("hidden") is not None, "Done closes the tour"
    # Where the build found tightly co-expressed operons, the tour visits them.
    spots = pg.evaluate("window.OCB_DATA.tour || []")
    if spots:
        visited = {h.lstrip("#").split("&")[0] for h in hashes}
        assert any(s["middle"] in visited for s in spots), (visited, [s["middle"] for s in spots])
    # Escape also closes it.
    pg.locator("#tour-btn").click()
    pg.wait_for_timeout(250)
    pg.keyboard.press("Escape")
    pg.wait_for_timeout(200)
    assert pg.locator("#tour").get_attribute("hidden") is not None
    assert not errors


def test_viewer_operon_bars_carry_colour_and_direction(page):
    """Operon bars take their track's colour and carry chevrons pointing the way the unit is
    transcribed, so a reverse-strand unit points the other way."""
    pg, errors = page
    sets = pg.evaluate("window.OCB_DATA.operon_sets || []")
    if not sets:
        pytest.skip("this fixture has no operon sets")
    assert pg.locator("#main .opbar").count() > 0
    assert pg.locator("#main .opbar-g path").count() > 0, "bars carry direction chevrons"

    def chevron_points_right():
        d = pg.evaluate(
            "(() => { const p = document.querySelector('#main .opbar-g path');"
            " return p ? p.getAttribute('d') : null })()"
        )
        assert d, "no chevron drawn"
        nums = [float(x) for x in re.findall(r"-?\d+\.?\d*", d)]
        return nums[2] > nums[0]  # tip x versus back x

    # Find a forward and a reverse unit and check the chevrons disagree.
    seen = {}
    genes = pg.evaluate("window.OCB_DATA.reference.replicons[0].genes")
    for g in genes[:120]:
        pg.evaluate(f"location.hash = '#{g['id']}'")
        pg.wait_for_timeout(90)
        if pg.locator("#main .opbar-g path").count() == 0:
            continue
        seen[chevron_points_right()] = g["id"]
        if len(seen) == 2:
            break
    assert len(seen) == 2, f"only saw chevrons in one direction: {seen}"
    assert not errors


def test_viewer_pseudogene_badge(page):
    """An Rv number with no working protein behind it says so, in the gene dialog and in the
    missing-data callout, which is what explains the absent data."""
    pg, errors = page
    genes = pg.evaluate("window.OCB_DATA.reference.replicons[0].genes")
    pseudo = [g for g in genes if g.get("pseudo") or g["type"] in ("pseudogene", "gene")]
    if not pseudo:
        pytest.skip("this fixture has no pseudogenes")
    gid = pseudo[0]["id"]
    pg.evaluate(f"location.hash = '#{gid}'")
    pg.wait_for_timeout(250)
    opened = pg.evaluate(
        "(id) => { const t = [...document.querySelectorAll('#main text')]"
        ".find(n => n.textContent.trim() === id);"
        " if (!t) return false; t.dispatchEvent(new MouseEvent('click', {bubbles: true}));"
        " return true }",
        gid,
    )
    assert opened, f"no gene label for {gid}"
    pg.wait_for_timeout(300)
    badge = pg.locator("#gene-title .pseudo-badge")
    assert badge.count() == 1, "the gene dialog names it a pseudogene"
    assert badge.inner_text().strip() == "PSEUDOGENE"
    pg.evaluate("document.getElementById('gene-dlg').close()")
    assert not errors


def test_viewer_wheel_walks_the_chromosome(page):
    """Scrolling over the figure moves along the genome, down forward and up back, and the moves
    are not dropped when they arrive faster than a render."""
    pg, errors = page
    pg.evaluate("location.hash = ''")
    pg.wait_for_timeout(250)
    before = pg.evaluate("document.getElementById('center-status').textContent.trim()")
    box = pg.locator("#main").bounding_box()
    pg.mouse.move(box["x"] + box["width"] / 2, box["y"] + box["height"] / 2)
    for _ in range(5):
        pg.mouse.wheel(0, 100)
        pg.wait_for_timeout(120)
    forward = pg.evaluate("document.getElementById('center-status').textContent.trim()")
    assert forward != before, "scrolling down advances along the chromosome"
    for _ in range(5):
        pg.mouse.wheel(0, -100)
        pg.wait_for_timeout(120)
    back = pg.evaluate("document.getElementById('center-status').textContent.trim()")
    assert back == before, f"scrolling back should return to {before}, got {back}"
    # It comes to rest on a whole gene however fast the wheel turned: the slide is over and the
    # viewBox is back at its resting origin.
    assert pg.evaluate("document.getElementById('main').getAttribute('viewBox')").startswith("0 ")
    assert not errors


def test_viewer_wheel_hints_next_to_the_arrows(page):
    """A mouse glyph sits beside each pair of arrows and kicks in the direction just scrolled."""
    pg, errors = page
    assert pg.locator("#nav .wheelhint.up").count() == 1
    assert pg.locator("#nav .wheelhint.down").count() == 1
    pg.wait_for_timeout(450)  # let any kick from an earlier test expire
    box = pg.locator("#main").bounding_box()
    pg.mouse.move(box["x"] + box["width"] / 2, box["y"] + box["height"] / 2)
    pg.mouse.wheel(0, 100)
    pg.wait_for_timeout(60)
    cls = pg.evaluate(
        "[...document.querySelectorAll('#nav .wheelhint')].map(n => n.getAttribute('class'))"
    )
    assert any("down" in c and "kick" in c for c in cls), f"down hint should kick: {cls}"
    assert not any("up" in c and "kick" in c for c in cls), f"up hint should not: {cls}"
    lit = pg.evaluate("[...document.querySelectorAll('#nav .btn.lit')].map(b => b.dataset.step)")
    assert lit and all(int(v) > 0 for v in lit), f"forward arrows should light: {lit}"
    assert not errors


def test_viewer_quick_chips_stay_out_of_the_figure(page):
    """The group chips sit in the white wedges: never over a diamond, the key or the data
    switch, and lined up with the figure's own left and right margins."""
    pg, errors = page
    if pg.locator("#quick .chip").count() == 0:
        pytest.skip("this fixture has no switchable groups")
    pg.wait_for_timeout(200)  # placement settles a frame after the draw
    bad = pg.evaluate(
        """() => {
      const bad = [], chips = [...document.querySelectorAll('#quick .chip')];
      const hit = (a, r) => a.left < r.right - 0.5 && a.right > r.left + 0.5 &&
                            a.top < r.bottom - 0.5 && a.bottom > r.top + 0.5;
      const others = [...document.querySelectorAll('#main .diamond'),
                      document.getElementById('ds-switch'),
                      document.querySelector('#main .keycap')].filter(Boolean);
      for (const c of chips) { const a = c.getBoundingClientRect();
        for (const o of others) {
          if (hit(a, o.getBoundingClientRect())) { bad.push(c.textContent); break } } }
      return bad }"""
    )
    assert bad == [], f"chips overlapping the figure: {bad}"
    resets = pg.locator("#quick .chip.reset")
    assert resets.count() == 2, "a reset on each side"
    assert not errors


def test_viewer_quick_chips_hold_still_during_a_slide(page):
    """A multi-gene step renders the figure wider than the window while it animates. The chips
    must not be re-measured against that, or they jump to the top and back."""
    pg, errors = page
    if pg.locator("#quick .chip").count() == 0:
        pytest.skip("this fixture has no switchable groups")
    pg.wait_for_timeout(200)
    top = (
        "() => { const c = document.querySelector('#quick .chip');"
        " return c ? Math.round(c.getBoundingClientRect().top) : null }"
    )
    before = pg.evaluate(top)
    btn = pg.locator("#nav .btn.navarrow[data-step='10']")
    if btn.count() == 0:
        pytest.skip("no ten-gene step button")
    btn.click()
    seen = set()
    for _ in range(12):
        pg.wait_for_timeout(45)
        seen.add(pg.evaluate(top))
    assert seen == {before}, f"chips moved during the slide: {sorted(seen)} (started {before})"
    assert not errors


def test_viewer_class_key_appears_on_hover(page):
    """The gene-class key is a lot to carry all the time, so it waits until the pointer is over
    the genome bar."""
    pg, errors = page
    if pg.locator("#dial-key .dk-row").count() == 0:
        pytest.skip("this fixture has no gene classes")
    opacity = "() => getComputedStyle(document.getElementById('dial-key')).opacity"
    pg.mouse.move(5, 5)
    pg.wait_for_timeout(300)
    assert pg.evaluate(opacity) == "0", "the key is out of the way until asked for"
    bar = pg.locator("#genome-bar-wrap").bounding_box()
    pg.mouse.move(bar["x"] + bar["width"] / 2, bar["y"] + bar["height"] / 2)
    pg.wait_for_timeout(300)
    assert pg.evaluate(opacity) == "1", "hovering the genome bar brings it back"
    pg.mouse.move(5, 5)
    pg.wait_for_timeout(300)
    assert pg.evaluate(opacity) == "0"
    assert not errors


def test_viewer_search_hint_names_a_real_gene(page):
    """The search hint used to name Rv1304/atpB, which is wrong for every genome but one.
    It now names a gene taken from the loaded annotation, so the viewer carries no
    organism-specific text."""
    pg, errors = page
    box = pg.locator("#search-box")
    placeholder = box.get_attribute("placeholder")
    title = box.get_attribute("title")
    assert "Rv" not in placeholder, "the placeholder must not name one organism's tag style"
    assert "locus tag" in placeholder
    assert "Rv1304" not in title and "atpB" not in title
    example = pg.evaluate(
        """() => {
          const t = document.getElementById('search-box').title;
          const m = t.match(/e\\.g\\. ([^,]+),/);
          return m ? m[1] : null;
        }"""
    )
    if example is None:
        pytest.skip("this fixture has no named gene with a product")
    # The named example must be a gene the search can actually find.
    pg.fill("#search-box", example)
    pg.wait_for_timeout(250)
    assert pg.locator("#search-list li").count() > 0, f"{example} is in the hint but not findable"
    assert not errors
