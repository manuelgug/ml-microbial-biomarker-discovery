"""Tiny metro-map renderer shared by the workflow diagrams of this project family.

A map is a set of coloured *lines* (data streams) that run left to right through *stations*
(pipeline steps). Conventions, identical in every repository:

* stop     white stadium on one or more lines; grows to fit every line that passes through it
* hub      white stadium spanning several lanes: lines merge there or split from there
* input    grey file box, where data enters the workflow (file name in monospace)
* output   green file box, a deliverable the workflow writes
* label    always *below* its marker: bold step name, then the tool / key parameter in grey
* phases   shaded columns with a numbered header, read left to right

Lines sharing a station run side by side, ordered top-to-bottom by the lane they end up on, so a
bundle fans out without crossings. Lane changes are drawn as 45 degree diagonals.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

INK, INK2, BAND, IN_FC, IN_EC, OUT_FC, OUT_EC = "#1b1b1f", "#5f6368", "#f3f4f7", "#eceef2", "#8a8f98", "#e2f3e6", "#3c8d50"
LW = 6.0          # line width (pt)
GAP = 0.15        # spacing between parallel lines (data units)
R = 0.17          # station half-width
DIAG_PAD = 0.3    # straight run between a station and the start of a diagonal
STAGGER = 0.13    # fan-out: each inner line turns this much later than the one outside it
UNIT = 0.68       # inches per data unit
FS_TITLE, FS_SUB, FS_PHASE, FS_LEG, FS_FILE = 13, 10.5, 13, 11.5, 12


class Metro:
    def __init__(self, lines):
        """lines: {key: (colour, legend name)} in legend order."""
        self.lines = lines
        self.st, self.routes, self.phases, self.notes = {}, {}, [], []

    # ---------------------------------------------------------------- building
    def _add(self, key, kind, x, y, title, sub, **kw):
        self.st[key] = dict(kind=kind, x=x, y=y, title=title, sub=sub, **kw)

    def stop(self, key, x, y, title, sub="", **kw):
        self._add(key, "stop", x, y, title, sub, **kw)

    def hub(self, key, x, span, title, sub="", **kw):
        self._add(key, "hub", x, min(span), title, sub, span=(min(span), max(span)), **kw)

    def input(self, key, x, y, title, sub="", **kw):
        self._add(key, "input", x, y, title, sub, **kw)

    def output(self, key, x, y, title, sub="", **kw):
        self._add(key, "output", x, y, title, sub, **kw)

    def route(self, line, stations, lane, bends=None):
        """lane: the y the line uses at hubs; bends: {(a, b): 'start'|'end'} to override diagonal placement."""
        self.routes[line] = dict(st=stations, lane=lane, bends=bends or {})

    def phase(self, x0, x1, name):
        self.phases.append((x0, x1, name))

    def note(self, x, y, text, color=INK2, **kw):
        self.notes.append((x, y, text, color, kw))

    # ---------------------------------------------------------------- geometry
    def _members(self, key):
        ls = [l for l in self.lines if l in self.routes and key in self.routes[l]["st"]]
        return sorted(ls, key=lambda l: (self.routes[l]["lane"], list(self.lines).index(l)))

    def _pos(self, line, key):
        s = self.st[key]
        if s["kind"] == "hub":
            y0, y1 = s["span"]
            return s["x"], min(max(self.routes[line]["lane"], y0), y1)
        m = self._members(key)
        return s["x"], s["y"] + (m.index(line) - (len(m) - 1) / 2) * GAP

    def _extent(self, key):
        """(y_top, y_bottom) of the marker."""
        s = self.st[key]
        if s["kind"] == "hub":
            return s["span"][0] - R, s["span"][1] + R
        if s["kind"] in ("input", "output"):
            return s["y"] - 0.3, s["y"] + 0.3
        n = max(len(self._members(key)), 1)
        h = (n - 1) * GAP / 2
        return s["y"] - h - R, s["y"] + h + R

    def _path(self, line, a, b):
        (x0, y0), (x1, y1) = self._pos(line, a), self._pos(line, b)
        dy = abs(y1 - y0)
        if dy < 1e-9:
            return [(x0, y0), (x1, y1)]
        bend = self.routes[line]["bends"].get((a, b))
        if bend is None:
            na = len(self._members(a)) if self.st[a]["kind"] != "hub" else 1
            nb = len(self._members(b)) if self.st[b]["kind"] != "hub" else 1
            bend = "start" if na > nb else "end"
        # fan-out / merge of a bundle: outer lines turn first so parallel diagonals never touch
        key = a if bend == "start" else b
        sib = [l for l in self._members(key) if self.st[key]["kind"] != "hub"]
        nxt = {}
        for l in sib:
            r = self.routes[l]["st"]
            i = r.index(key)
            j = i + 1 if bend == "start" else i - 1
            if 0 <= j < len(r):
                nxt[l] = self._pos(l, r[j])[1] - self._pos(l, key)[1]
        same = [l for l in nxt if nxt[l] * (y1 - y0) > 0]
        same.sort(key=lambda l: -abs(nxt[l]))
        stag = same.index(line) * STAGGER if line in same else 0.0
        pad = self.st[key].get("fan_pad", DIAG_PAD)
        room = x1 - x0 - DIAG_PAD - pad - stag
        dx = min(dy, room) if room > 0 else (x1 - x0) * 0.5
        if bend == "start":
            xa = x0 + (pad + stag if room > 0 else (x1 - x0) * 0.25)
            return [(x0, y0), (xa, y0), (xa + dx, y1), (x1, y1)]
        xb = x1 - (pad + stag if room > 0 else (x1 - x0) * 0.25)
        return [(x0, y0), (xb - dx, y0), (xb, y1), (x1, y1)]

    # ---------------------------------------------------------------- drawing
    def render(self, out_base, footer=None):
        xs = [s["x"] for s in self.st.values()]
        tops = [self._extent(k)[0] for k in self.st]
        bots = [self._extent(k)[1] for k in self.st]
        x_min, x_max = min(xs) - 1.1, max(xs) + 1.1
        y_top, y_bot = min(tops) - 0.95, max(bots) + 1.05      # room for phase headers / lowest labels
        if self.phases:
            x_min, x_max = min(x_min, min(p[0] for p in self.phases)), max(x_max, max(p[1] for p in self.phases))
        leg_h = 0.75
        fig = plt.figure(figsize=((x_max - x_min) * UNIT, (y_bot - y_top + leg_h) * UNIT))
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_bot + leg_h, y_top)
        ax.set_aspect("equal")
        ax.axis("off")

        # phases: alternating shaded columns, numbered headers
        for i, (p0, p1, name) in enumerate(self.phases):
            if i % 2 == 0:
                ax.add_patch(FancyBboxPatch((p0, y_top + 0.05), p1 - p0, y_bot - y_top - 0.1,
                                            boxstyle="round,pad=0,rounding_size=0.18", fc=BAND, ec="none", zorder=0))
            ax.text((p0 + p1) / 2, y_top + 0.38, name, ha="center", va="center", fontsize=FS_PHASE,
                    fontweight="bold", color=INK2, zorder=1)

        # lines
        for line, r in self.routes.items():
            c = self.lines[line][0]
            ls = r.get("ls", "-")
            for a, b in zip(r["st"], r["st"][1:]):
                px, py = zip(*self._path(line, a, b))
                ax.plot(px, py, c=c, lw=LW, solid_capstyle="round", solid_joinstyle="round", zorder=2)

        # markers + labels
        texts = []
        for k, s in self.st.items():
            t, b = self._extent(k)
            x = s["x"]
            if s["kind"] in ("stop", "hub"):
                w = 2 * R
                ax.add_patch(FancyBboxPatch((x - R, t), w, b - t, boxstyle=f"round,pad=0,rounding_size={R}",
                                            fc="white", ec=INK, lw=2.3, zorder=4))
            else:
                fc, ec = (IN_FC, IN_EC) if s["kind"] == "input" else (OUT_FC, OUT_EC)
                ax.add_patch(FancyBboxPatch((x - 0.3, t), 0.6, b - t, boxstyle="round,pad=0,rounding_size=0.08",
                                            fc=fc, ec=ec, lw=2.0, zorder=4))
                # dog-ear so it reads as a file
                ax.plot([x + 0.12, x + 0.3], [t, t + 0.18], c=ec, lw=1.6, zorder=5)
            pos = s.get("label", "below")
            dx = s.get("dx", 0.0)
            mono = s["kind"] in ("input", "output") and s.get("mono", s["kind"] == "input")
            tkw = dict(fontsize=FS_FILE if mono else FS_TITLE, fontweight="bold", color=INK, zorder=6,
                       family="DejaVu Sans Mono" if mono else "DejaVu Sans")
            skw = dict(fontsize=FS_SUB, color=INK2, style="italic", zorder=6, linespacing=1.25)
            if pos == "below":
                texts.append(ax.text(x + dx, b + 0.12, s["title"], ha="center", va="top", **tkw))
                texts.append(ax.text(x + dx, b + 0.47, s["sub"], ha="center", va="top", **skw))
            elif pos == "above":
                texts.append(ax.text(x + dx, t - 0.47, s["title"], ha="center", va="bottom", **tkw))
                texts.append(ax.text(x + dx, t - 0.12, s["sub"], ha="center", va="bottom", **skw))
            else:  # right / left of the marker, vertically centred
                ha, xx = ("left", x + 0.42) if pos == "right" else ("right", x - 0.42)
                ym = (t + b) / 2
                texts.append(ax.text(xx, ym - 0.04, s["title"], ha=ha, va="bottom", **tkw))
                texts.append(ax.text(xx, ym + 0.04, s["sub"], ha=ha, va="top", **skw))

        for x, y, text, c, kw in self.notes:
            texts.append(ax.text(x, y, text, color=c, fontsize=kw.pop("fontsize", FS_SUB), style=kw.pop("style", "italic"),
                    zorder=6, **{"ha": "center", "va": "center", **kw}))

        # legend (bottom, wrapped to the map width)
        rend = fig.canvas.get_renderer()
        widths = []
        for key, (c, name) in self.lines.items():
            t = ax.text(0, 0, name, fontsize=FS_LEG)
            widths.append(t.get_window_extent(renderer=rend).width / fig.dpi / UNIT)
            t.remove()
        rows, lx = [[]], x_min + 0.5
        for (key, (c, name)), w in zip(self.lines.items(), widths):
            if rows[-1] and lx + 0.75 + w > x_max - 0.3:
                rows.append([])
                lx = x_min + 0.5
            rows[-1].append((lx, c, name))
            lx += 0.75 + w + 0.6
        leg_h = 0.3 + 0.5 * len(rows)
        fig.set_size_inches((x_max - x_min) * UNIT, (y_bot - y_top + leg_h) * UNIT)
        ax.set_ylim(y_bot + leg_h, y_top)
        for i, row in enumerate(rows):
            ly = y_bot + 0.4 + 0.5 * i
            for lx, c, name in row:
                ax.plot([lx, lx + 0.55], [ly, ly], c=c, lw=LW, solid_capstyle="round", zorder=2)
                ax.text(lx + 0.75, ly, name, va="center", fontsize=FS_LEG, color=INK, zorder=6)
        if footer:
            ax.text(x_max - 0.3, y_bot + 0.4, footer, ha="right", va="center", fontsize=FS_SUB, color=INK2, zorder=6)

        # report overlapping labels, and labels crossed by a line, so layouts can be fixed by hand
        rend = fig.canvas.get_renderer()
        inv = ax.transData.inverted()
        boxes = []
        for t in texts:
            if t.get_text():
                bb = t.get_window_extent(renderer=rend).expanded(1.0, 1.0)
                (bx0, by1), (bx1, by0) = inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
                boxes.append((t.get_text().split("\n")[0], bx0, bx1, by0, by1))
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                a, b2 = boxes[i], boxes[j]
                if a[1] < b2[2] + 0.12 and b2[1] < a[2] + 0.12 and a[3] < b2[4] - 0.02 and b2[3] < a[4] - 0.02:
                    print(f"  overlap: {a[0]!r} x {b2[0]!r}")
        for line, r in self.routes.items():
            for a, b in zip(r["st"], r["st"][1:]):
                pts = self._path(line, a, b)
                for (px0, py0), (px1, py1) in zip(pts, pts[1:]):
                    for name, bx0, bx1, by0, by1 in boxes:
                        for f in [i / 40 for i in range(41)]:
                            qx, qy = px0 + f * (px1 - px0), py0 + f * (py1 - py0)
                            if bx0 < qx < bx1 and by0 - 0.05 < qy < by1 + 0.05:
                                print(f"  line {line} crosses label {name!r}")
                                break
        if x_max - x_min > 0:
            print(f"  size: {(x_max - x_min) * UNIT:.1f} x {(y_bot - y_top + leg_h) * UNIT:.1f} in")

        for ext in ("png", "svg"):
            fig.savefig(f"{out_base}.{ext}", dpi=200, facecolor="white", bbox_inches="tight", pad_inches=0.12, metadata={"Date": None} if ext == "svg" else None)
        plt.close(fig)
