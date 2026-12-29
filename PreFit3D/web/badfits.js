'use strict';
// Box "Bad fits": events marked by the user.  The list is kept on the disk by scripts/badfits.py, which listens on the port of the WebGUI + 1.
(() => {
    // behind JupyterHub: .../proxy/8089/ -> .../proxy/8090/ ; directly: port + 1
    const behindProxy = location.pathname.match(/^(.*\/proxy\/)(\d+)(\/.*)?$/);
    const BASE = behindProxy ?
        `${location.origin}${behindProxy[1]}${Number(behindProxy[2]) + 1}/` :
        `${location.protocol}//${location.hostname}:${Number(location.port) + 1}/`;
    let list = [], ready = false;

    const box = document.createElement('details');
    box.className = 'group collapsible';
    box.id = 'badBox';
    box.open = true;
    box.innerHTML =
        '<summary title="Click to expand / collapse">Bad fits (<span id="badCount">0</span>)</summary>' +
        '<input id="badComment" type="text" maxlength="500" placeholder="comment (optional), Enter = add" aria-label="Comment to the bad fit" style="width:100%;box-sizing:border-box">' +
        '<div class="buttons"><button type="button" id="badAdd" title="Add the shown event to the list of bad fits, or take it off the list [B]"></button></div>' +
        '<p id="badState" class="hint"></p><ul id="badList" style="list-style:none;padding:0;max-height:220px;overflow-y:auto;font-size:13px"></ul>';
    $('markersBox').before(box);

    const current = () => {
        const s = state.view?.status;
        return s && String(s.file || '').includes(window.PREFIT3D.set) ? Number(s.eventId) : null;
    };
    const shown = () => $('algorithms').querySelector('[aria-checked="true"]')?.dataset.name || '';
    const entry = (event) => list.find((r) => Number(r.event) === event);

    function draw() {
        const event = current(), mine = event === null ? null : entry(event),
              comment = $('badComment').value.trim();
        $('badCount').textContent = list.length;
        $('badAdd').disabled = !ready || event === null;
        $('badAdd').textContent = !mine         ? `Add event ${event ?? ''} to bad fits (B)` :
            comment && comment !== mine.comment ? 'Save the new comment (B)' :
                                                  `Take event ${event} off the list (B)`;
        $('badAdd').style.background = mine ? '#ffe1dc' : '';
        $('badList').replaceChildren(...list.map((r) => {
            const row = document.createElement('li'), go = document.createElement('button'),
                  off = document.createElement('button'), text = document.createElement('span');
            row.style.cssText = 'display:flex;gap:6px;align-items:center;padding:1px 0';
            go.type = off.type = 'button';
            go.textContent = r.event;
            go.title = `run ${r.run}, event ${r.run_event}, ${r.algorithm}, ${r.time}: show it`;
            go.style.cssText =
                `min-width:48px;padding:1px 4px;${Number(r.event) === event ? 'font-weight:700;border-color:#c01818' : ''}`;
            go.onclick = () => {
                if (confirmClickedTrack('leave'))
                    sendCommand('gotoListPosition', {position: Number(r.event) + 1});
            };
            text.textContent = [
                r.algorithm === 'PreFit3D' ? '' : r.algorithm, r.comment
            ].filter(Boolean).join(': ');
            text.style.cssText = 'flex:1;overflow-wrap:anywhere';
            off.textContent = '×';
            off.title = `Take event ${r.event} off the list`;
            off.style.cssText = 'padding:1px 7px';
            off.onclick = () => send('remove', {event: Number(r.event)});
            row.append(go, text, off);
            return row;
        }));
    }

    async function call(path, body) {
        const response = await fetch(
            BASE + path,
            body ? {
                method: 'POST',
                headers: {'Content-Type': 'application/json'},
                body: JSON.stringify(body)
            } :
                   {});
        const reply = await response.json();
        if (!reply.ok)
            throw new Error(reply.error);
        list = reply.events;
        ready = true;
    }
    async function send(path, body) {
        try {
            await call(path, body);
            $('badState').textContent = path === 'add' ? `Event ${body.event} saved.` :
                                                         `Event ${body.event} taken off the list.`;
            if (body.event === current())
                $('badComment').value = '';
        } catch (error) {
            $('badState').textContent = `NOT SAVED: ${error.message}`;
        }
        draw();
    }
    function toggle() {
        const event = current(), comment = $('badComment').value.trim(),
              mine = event === null ? null : entry(event);
        if (event === null || !ready)
            return;
        if (mine && (!comment || comment === mine.comment))
            send('remove', {event});
        else
            send('add', {event, algorithm: shown(), comment});
    }

    $('badAdd').onclick = (e) => {
        toggle();
        e.target.blur();
    };
    $('badComment').addEventListener('input', draw);
    $('badComment').addEventListener('keydown', (e) => {
        if (e.key === 'Enter') {
            e.preventDefault();
            if (e.target.value.trim())
                toggle();
            e.target.blur();
        }
    });
    document.addEventListener('keydown', (e) => {
        if (e.ctrlKey || e.metaKey || e.altKey || document.querySelector('dialog[open]'))
            return;
        if (/^(TEXTAREA|SELECT)$/.test(e.target.tagName) ||
            (e.target.tagName === 'INPUT' && !/^(checkbox|radio)$/.test(e.target.type)))
            return;
        if (e.key === 'b' || e.key === 'B')
            toggle();
    });
    const old = updateControls;
    let last = null;
    updateControls = function(status) {
        old(status);
        if (current() !== last) {
            last = current();
            $('badComment').value = '';
            $('badState').textContent = ready ? '' : $('badState').textContent;
        }
        draw();
    };
    const load = () =>
        call('list')
            .then(
                () => { $('badState').textContent = ''; },
                () => {
                    ready = false;
                    $('badState').textContent =
                        'The list is not available: start the page with PreFit3D/webgui.sh';
                    setTimeout(load, 5000);
                })
            .then(draw);
    load();
    draw();
})();
