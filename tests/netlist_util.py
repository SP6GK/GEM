"""Build small KiCad XML netlists for tests without running kicad-cli."""
from xml.sax.saxutils import escape


def make_netlist(comps, nets):
    """comps: [(ref, part, value, {field: text}) | (ref, part, value)],
    nets: {name: [(ref, pin), ...]}; part may be 'lib:part' (default lib gem_rf)."""
    out = ["<export version=\"E\"><components>"]
    for c in comps:
        ref, part, value = c[:3]
        fields = c[3] if len(c) > 3 else {}
        lib, _, p = part.rpartition(":")
        lib = lib or "gem_rf"
        fx = "".join(f"<field name=\"{escape(k)}\">{escape(v)}</field>" for k, v in fields.items())
        out.append(f"<comp ref=\"{ref}\"><value>{escape(value)}</value>"
                   f"<fields>{fx}</fields><libsource lib=\"{lib}\" part=\"{p}\" description=\"\"/></comp>")
    out.append("</components><nets>")
    for i, (name, nodes) in enumerate(nets.items(), 1):
        nx = "".join(f"<node ref=\"{r}\" pin=\"{p}\"/>" for r, p in nodes)
        out.append(f"<net code=\"{i}\" name=\"{escape(name)}\">{nx}</net>")
    out.append("</nets></export>")
    return "".join(out)


SUB = ("SUB1", "MSUB", "Er=4.4, H=1.6mm, T=35um, TanD=0.02")


def simple_line(extra_comps=(), extra_nets=None, line="W=3.02mm, L=50mm"):
    comps = [SUB, ("P1", "PORT", "Num=1"), ("P2", "PORT", "Num=2"), ("TL1", "MLIN", line), *extra_comps]
    nets = {"/IN": [("P1", "1"), ("TL1", "1")], "/OUT": [("TL1", "2"), ("P2", "1")]}
    nets.update(extra_nets or {})
    return make_netlist(comps, nets)
