from taxseedo.classify import Hit
from taxseedo.plot import MAX_SLICES, _slices, bubble_plot, donut_chart


def hits(count):
    return [
        Hit("bacteria" if i % 3 else "fungi", str(i), f"Taxon {i}", 1000 - i, 1.0, 1.0, 10)
        for i in range(count)
    ]


def test_slices_group_small_hits():
    counts, labels, colours = _slices(hits(MAX_SLICES + 5))
    assert len(counts) == len(labels) == len(colours) == MAX_SLICES + 1
    assert labels[-1] == "Other (5 taxa)"
    assert counts[-1] == sum(1000 - i for i in range(MAX_SLICES, MAX_SLICES + 5))


def test_donut_chart(tmp_path):
    donut_chart(hits(3), tmp_path / "plain.png", "species")
    donut_chart(hits(30), tmp_path / "prob.png", "genus", probability=0.42)
    assert (tmp_path / "plain.png").stat().st_size > 0
    assert (tmp_path / "prob.png").stat().st_size > 0


def test_bubble_plot(tmp_path):
    bubble_plot(hits(12), tmp_path / "bubble.png")
    bubble_plot(hits(1), tmp_path / "single.png")
    assert (tmp_path / "bubble.png").is_file()
    assert (tmp_path / "single.png").is_file()
