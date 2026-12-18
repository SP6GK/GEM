"""openEMS port for a strip between two ground planes at unequal distances (spec §8.9, M19).

openEMS' StripLinePort assumes a centred strip: probes to both planes averaged with weight 1/2 and
equal excitation above and below. With unequal heights h_up, h_dn the two planes form a parallel-
plate waveguide whose TEM mode (planes at different potentials) the port must neither excite nor
measure:

* parallel-plate mode: the strip floats at the linear potential fraction, so
  V_up = V - V_pp h_up/H, V_dn = V + V_pp h_dn/H (V = stripline voltage, H = h_up + h_dn); the
  probe weights w_up = h_dn/H, w_dn = h_up/H cancel V_pp exactly (1/2, 1/2 when centred);
* excitation: the stripline TEM field E = V/h on each side (upper box h_up, lower box h_dn).

A microstrip-type port (probe and excitation towards one plane only) on an asymmetric stripline read
Z0 7-13 % high in M19 (parallel-plate mode launched and measured).
"""
from __future__ import annotations

import numpy as np
from openEMS.ports import StripLinePort, CheckNyDir


class AsymStripLinePort(StripLinePort):
    def __init__(self, CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, h_up, h_dn, excite=0, **kw):
        from openEMS.ports import Port
        Port.__init__(self, CSX, port_nr=port_nr, start=start, stop=stop, excite=excite, **kw)
        self.prop_ny = CheckNyDir(prop_dir)
        exc_vec = np.zeros(3)
        exc_vec[CheckNyDir(exc_dir)] = 1.0
        self.height_ny = int(np.argmax(np.abs(exc_vec)))
        prop_vec = np.zeros(3)
        prop_vec[self.prop_ny] = 1.0
        self.width_ny = int(np.argmax(np.abs(np.cross(prop_vec, exc_vec))))
        self.direction = np.sign(stop[self.prop_ny] - start[self.prop_ny])
        feed_shift = kw.get("FeedShift", 0)
        nstart, nstop = np.minimum(start, stop), np.maximum(start, stop)
        metal_prop.AddBox(np.array(start), np.array(stop), priority=self.priority)
        self.port_props.append(metal_prop)
        measplane_pos = 0.5 * (nstart[self.prop_ny] + nstop[self.prop_ny])
        if "MeasPlaneShift" in kw:
            measplane_pos = start[self.prop_ny] + self.direction * kw["MeasPlaneShift"]
        mesh = CSX.GetGrid()
        prop_lines = mesh.GetLines(self.prop_ny)
        idx = int(np.argmin(np.abs(prop_lines - measplane_pos)))
        idx = max(1, min(idx, len(prop_lines) - 2))
        meshlines = prop_lines[idx - 1:idx + 2]
        if self.direction < 0:
            meshlines = meshlines[::-1]
        self.measplane_shift = abs(meshlines[1] - start[self.prop_ny])
        self.U_delta = np.diff(meshlines)
        self.I_delta = np.diff(meshlines[:2] + np.diff(meshlines) / 2.0)
        width_lines = mesh.GetLines(self.width_ny)
        w_center = 0.5 * (nstart[self.width_ny] + nstop[self.width_ny])
        sl_w2 = width_lines[int(np.argmin(np.abs(width_lines - w_center)))]
        hh = h_up + h_dn
        sides = [(+1, h_up, h_dn / hh), (-1, h_dn, h_up / hh)]          # (sign, height, probe weight)
        self.U_filenames = []
        for n, (s1, s2) in enumerate([("A1", "A2"), ("B1", "B2"), ("C1", "C2")]):
            v_pt = np.zeros(3)
            v_pt[self.prop_ny] = meshlines[n]
            v_pt[self.width_ny] = sl_w2
            v_pt[self.height_ny] = start[self.height_ny]
            for s, (sign, h, wgt) in zip((s1, s2), sides):
                hv = np.zeros(3)
                hv[self.height_ny] = h
                u_name = self.lbl_temp.format("ut") + s
                self.U_filenames.append(u_name)
                u_probe = self._AddProbe(CSX, u_name, p_type=0, weight=wgt)
                u_probe.AddBox(v_pt, v_pt + sign * hv, priority=self.priority)
                self.port_props.append(u_probe)
        height_lines = mesh.GetLines(self.height_ny)
        h_idx = int(np.argmin(np.abs(height_lines - start[self.height_ny])))
        h_idx = max(2, min(h_idx, len(height_lines) - 3))
        w0 = int(np.argmin(np.abs(width_lines - nstart[self.width_ny])))
        w0 = max(1, min(w0, len(width_lines) - 1))
        w1 = int(np.argmin(np.abs(width_lines - nstop[self.width_ny])))
        w1 = max(0, min(w1, len(width_lines) - 2))
        i0, i1 = np.zeros(3), np.zeros(3)
        i0[self.width_ny] = 0.5 * (width_lines[w0 - 1] + width_lines[w0])
        i0[self.height_ny] = 0.5 * (height_lines[h_idx - 2] + height_lines[h_idx - 1])
        i1[self.width_ny] = 0.5 * (width_lines[w1] + width_lines[w1 + 1])
        i1[self.height_ny] = 0.5 * (height_lines[h_idx + 1] + height_lines[h_idx + 2])
        self.I_filenames = []
        for n, s in enumerate(["A", "B"]):
            a, b = i0.copy(), i1.copy()
            a[self.prop_ny] = b[self.prop_ny] = 0.5 * (meshlines[n] + meshlines[n + 1])
            i_name = self.lbl_temp.format("it") + s
            self.I_filenames.append(i_name)
            i_probe = self._AddProbe(CSX, i_name, p_type=1, weight=self.direction, norm_dir=self.prop_ny)
            i_probe.AddBox(a, b)
            self.port_props.append(i_probe)
        if excite != 0:
            feed_idx = int(np.argmin(np.abs(prop_lines - (start[self.prop_ny] + feed_shift * self.direction))))
            ex0 = np.zeros(3)
            ex0[self.prop_ny] = prop_lines[feed_idx]
            ex0[self.width_ny] = nstart[self.width_ny]
            ex0[self.height_ny] = nstart[self.height_ny]
            ex1 = ex0.copy()
            ex1[self.width_ny] = nstop[self.width_ny]
            for lbl, (sign, h, _) in zip(("excite_1", "excite_2"), sides):
                ev = np.zeros(3)
                ev[self.height_ny] = sign * excite * hh / (2 * h)            # E = V / h on each side
                hv = np.zeros(3)
                hv[self.height_ny] = sign * h
                exc = CSX.AddExcitation(self.lbl_temp.format(lbl), exc_type=0, exc_val=ev, delay=self.delay)
                exc.AddBox(ex0, ex1 + hv, priority=self.priority)
                self.port_props.append(exc)
