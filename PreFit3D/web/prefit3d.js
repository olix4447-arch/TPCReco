'use strict';
// PreFit3D as one more algorithm of the WebGUI.  The results were computed by scripts/fit.py and are in prefit3d_data.js (window.PREFIT3D, made by scripts/webdata.py): 14 free parameters, the main version.  ?par=18 at the end of the address: prefit3d_data_18.js;
// this file only draws them on the pictures sent by the server.  The server and app.js are not changed.
(() => {
    const NAME = 'PreFit3D', S3 = Math.sqrt(3) / 2;
    const AXES = [[0, 1], [S3, -0.5], [-S3, -0.5]];  // (x, y) -> U, V, W [mm]
    const COLORS = ['#ff0000', '#00cc00', '#ff8c00'];
    let on = true, DATA = null;
    const loader = document.createElement('script');
    loader.src = `static/prefit3d_data${new URLSearchParams(location.search).get('par') === '18' ? '_18' : ''}.js`;
    loader.onload = () => {
        DATA = window.PREFIT3D;
        if (state.view)
            render(state.view);
    };
    document.head.append(loader);

    const eventOf = (status) =>
        (DATA && status && String(status.file || '').includes(DATA.set) ?
             DATA.events[Number(status.eventId)] :
             null);
    const visible = (status) =>
        on && !status.flags.recoMode;  // manual reconstruction: the picture of the server
    const arms = (e) => [e.c, ...[e.e2, e.e3].filter(Boolean).map((p) => [e.c[0], p])];
    const names = (e) => (e.h === 16 ? ['α', '¹²C'] : ['α 1', 'α 2', 'α 3']);
    const dot = (x, y, color, size, name) => ({
        x: [x],
        y: [y],
        color,
        symbol: 'circle',
        size,
        lineColor: '#ffffff',
        lineWidth: 1.5,
        ...(name ? {name} : {})
    });

    function strips(panel, plane, e) {
        const u = (p) => AXES[plane][0] * p[0] + AXES[plane][1] * p[1];
        const lines = arms(e).map(
            (points, i) =>
                ({x: points.map((p) => p[2]), y: points.map(u), color: COLORS[i], width: 3}));
        const ends = arms(e).map((points, i) => {
            const p = points[points.length - 1];
            return dot(p[2], u(p), COLORS[i], 7);
        });
        return {...panel, lines, markers: [...ends, dot(e.c[0][2], u(e.c[0]), '#000000', 9)]};
    }

    function charge(panel, e) {
        const x = e.d.map((_, i) => e.x0 + i * DATA.bin), top = 1.25 * Math.max(...e.d, ...e.m);
        return {
            kind: 'plot',
            title: 'Charge along the axis of the α (vertex at 0)',
            xTitle: 'distance from the vertex [mm]',
            yTitle: 'charge [10³ ADC / mm]',
            xRange: [x[0] - 1, x[x.length - 1] + 1],
            yRange: [Math.min(0, ...e.d), top],
            series: [
                {x, y: e.m, color: '#d00000', width: 3, name: 'PreFit3D model'},
                {x: [0, 0], y: [0, top], color: '#000000', width: 1, dash: 'dot', name: 'vertex'}
            ],
            markers: [{
                x,
                y: e.d,
                color: '#157a37',
                symbol: 'circle',
                size: 7,
                lineColor: '#157a37',
                name: 'data'
            }],
        };
    }

    function plane(panel, e) {
        // the outline of the readout plane stays, the tracks of the server are thin lines with 2 points
        const outline = (panel.series || []).filter((s) => s.x.length > 2);
        const series = arms(e).map((points, i) => ({
                                       x: points.map((p) => p[0]),
                                       y: points.map((p) => p[1]),
                                       color: COLORS[i],
                                       width: 3,
                                       name: names(e)[i]
                                   }));
        return {
            ...panel,
            series: [...outline, ...series],
            markers: [dot(e.c[0][0], e.c[0][1], '#000000', 9, 'vertex')]
        };
    }

    function replace(panels, e) {
        let strip = 0;
        return panels.map((panel) => {
            if (panel.kind === 'heatmap' && /^[UVW] \[/.test(panel.yTitle || ''))
                return strips(panel, strip++, e);
            if (/^Charge along/.test(panel.title || ''))
                return charge(panel, e);
            if (/readout plane/.test(panel.title || ''))
                return plane(panel, e);
            return panel;
        });
    }

    function report(e) {
        const B = '\x1b[34m', R = '\x1b[31m', O = '\x1b[0m', f = (v, n = 1) => v.toFixed(n),
              p = (v) => `(${v.map((a) => f(a)).join(', ')})`, end = e.c[e.c.length - 1];
        const out = [
            `${B}PreFit3D: ${O}${e.h === 16 ? '¹⁶O → α + ¹²C' : '¹²C → α + ⁸Be → 3α'}   ${B}run ${O}${e.run}  ${B}event ${O}${e.re}   ${B}free parameters ${O}${DATA.par || 18}`,
            `${B}Reaction energy (centre of mass) [MeV]: ${O}${f(e.E, 2)}   ${B}energy of the α [MeV]: ${O}${f(e.Ea, 2)}`,
            `${B}Lengths of the arms [mm]: ${O}${[e.L, e.L2, e.L3].map((v, i) => (v ? `${names(e)[i]} ${f(v)}` : '')).filter(Boolean).join(',  ')}`,
            `${B}α to the beam: ${O}theta ${f(e.th, 0)}°, phi ${f(e.ph, 0)}° (0 = +y, 90 = +z, up the drift axis)`,
            `${B}Vertex (x, y, z) [mm]: ${O}${p(e.c[0])}   ${e.ib ? 'inside the beam' : `${R}outside the beam (more than 8 mm from y = -1.8)${O}`}`,
            `${B}End of ${names(e)[0]}: ${O}${p(end)}`, `${B}End of ${names(e)[1]}: ${O}${p(e.e2)}`
        ];
        if (e.e3)
            out.push(`${B}End of ${names(e)[2]}: ${O}${p(e.e3)}`);
        out.push(
            '', `${B}Quality (cost per pixel, typical 1.6): ${O}${f(e.k, 2)}${e.k > 3 ? `${R}  poor fit${O}` : ''}`,
            `${B}¹⁶O against ¹²C: ${O}${f(e.rs)} (above 0: ¹⁶O, below 0: ¹²C)`,
            `${B}Single α test: ${O}${f(e.al)}${e.al < 0 ? `${R}  looks like a single α${O}` : ' (below 0: like a single α)'}`);
        out.push(`${B}Drift distance from the width of the track: ${O}${f(e.dr, 0)} cm${e.dr > 14 ? `${R}  long: probably not from the beam${O}` : ' (beam: 10 cm)'}`);
        if (e.note)
            out.push(`${B}Checked by eye: ${O}${e.bad ? R : ''}${e.note}${O}`);
        out.push(
            '', 'u + v + w = 0 for every point of the track.',
            '"& Save" stores the track of the server algorithm (tpcReco, shu or prefilter), not PreFit3D: its results are in wyniki/PreFit3D_strict' +
                (DATA.par === 14 ? '' : '_18par') + '.csv.');
        return out.join('\n');
    }

    const oldControls = updateControls, oldPanels = renderPanels, oldText = renderRecoText,
          oldSelect = selectAlgorithm;
    updateControls = function(status) {
        oldControls(status);
        let button = $('algorithms').querySelector(`[data-name="${NAME}"]`);
        if (!button) {
            button = document.createElement('button');
            Object.assign(button, {
                type: 'button',
                textContent: NAME,
                title:
                    'one 3D model of the whole event fitted to the pixels of U, V and W, started from the prefilter ends; computed before for the strict events'
            });
            button.dataset.name = NAME;
            button.setAttribute('role', 'radio');
            button.onclick = () => selectAlgorithm(NAME);
            $('algorithms').prepend(button);
        }
        for (const b of $('algorithms').children)
            b.setAttribute(
                'aria-checked',
                String(visible(status) ? b === button : b.dataset.name === status.algorithm));
        button.disabled = !status.enabled.algorithm;
    };
    renderPanels = function(panels, status) {
        const e = visible(status) ? eventOf(status) : null;
        oldPanels(e ? replace(panels, e) : panels, status);
    };
    renderRecoText = function(text) {
        const status = state.view?.status;
        if (!status || !visible(status))
            return oldText(text);
        const e = eventOf(status);
        oldText(
            e ? report(e) :
                !DATA ?
                'PreFit3D: loading the results' :
                'PreFit3D: no result for this event (computed for the strict set only). The track shown is from the server.');
    };
    selectAlgorithm = function(name) {
        const status = state.view?.status;
        if (!status)
            return;
        if (name === NAME) {
            if (!on && confirmClickedTrack('leave')) {
                on = true;
                render(state.view);
            }
            return;
        }
        if (name === status.algorithm) {
            if (on) {
                on = false;
                render(state.view);
            }
            return;
        }
        if (confirmClickedTrack('leave')) {
            on = false;
            sendCommand('algorithm', {name});
        }
    };
    selectNextAlgorithm = function() {
        const status = state.view?.status,
              all = [NAME, ...(status?.algorithms || []).map((a) => a.name)];
        selectAlgorithm(all[(all.indexOf(on ? NAME : status.algorithm) + 1) % all.length]);
    };
    if (state.view)
        render(state.view);
})();
