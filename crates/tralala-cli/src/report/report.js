// tralala report: optional interactivity. Without this script every read is in the markup and the
// page reads the same; the script only reveals the controls, links highlights, zooms and sorts.
(function () {
  'use strict';
  var doc = document;
  function all(sel, root) {
    return Array.prototype.slice.call((root || doc).querySelectorAll(sel));
  }
  all('.ctl[hidden]').forEach(function (c) { c.hidden = false; });

  // A read's dot and its pileup row share data-r within one locus section; the plot it was picked
  // in names it in its caption line (aria-live). One tab stop per plot: arrow keys pick a read.
  function caption(plot, text) {
    var host = plot && plot.closest('.pile, .ctxw'), cap = host && host.querySelector('.cap');
    if (cap) cap.textContent = text;
  }
  function mark(read, on) {
    var sec = read.closest('section') || doc, title = read.querySelector('title');
    all('[data-r="' + read.getAttribute('data-r') + '"]', sec).forEach(function (n) {
      n.classList.toggle('hl', on);
    });
    caption(read.closest('svg.reads, svg.ctx'), on && title ? title.textContent : '');
  }
  function hover(on) {
    return function (ev) {
      var t = ev.target.closest && ev.target.closest('[data-r]');
      if (t) mark(t, on);
    };
  }
  doc.addEventListener('mouseover', hover(true));
  doc.addEventListener('mouseout', hover(false));
  all('svg.reads, svg.ctx').forEach(function (plot) {
    var picked = -1;
    function reads() {
      return all('[data-r]', plot).filter(function (n) { return n.getClientRects().length; });
    }
    function clear() {
      var rs = reads();
      if (picked >= 0 && rs[picked]) mark(rs[picked], false);
      picked = -1;
    }
    function pick(i) {
      var rs = reads();
      clear();
      if (!rs.length) return;
      picked = ((i % rs.length) + rs.length) % rs.length;
      mark(rs[picked], true);
    }
    plot.addEventListener('keydown', function (ev) {
      var step = { ArrowDown: 1, ArrowRight: 1, ArrowUp: -1, ArrowLeft: -1 }[ev.key];
      if (step) {
        ev.preventDefault();
        pick(picked < 0 ? (step > 0 ? 0 : -1) : picked + step);
      } else if (ev.key === 'Escape') {
        clear();
      }
    });
    plot.addEventListener('blur', clear);
  });

  // Pileups: lay the visible rows out top to bottom; zoom scales the width inside a scroller.
  function layout(pile) {
    var svg = pile.querySelector('svg.reads'), y = 4, open = pile.classList.contains('all');
    all('g.rd', svg).forEach(function (g) {
      if (open || !g.classList.contains('x')) {
        g.setAttribute('transform', 'translate(0,' + y + ')');
        y += 8;
      }
    });
    svg.setAttribute('height', y + 4);
  }
  all('.pile').forEach(function (pile) {
    var zoom = 1, inner = pile.querySelector('.zi');
    all('button[data-act]', pile).forEach(function (b) {
      b.addEventListener('click', function () {
        var act = b.getAttribute('data-act');
        if (act === 'all') {
          var open = pile.classList.toggle('all');
          b.setAttribute('aria-expanded', open);
          b.textContent = open ? 'Show fewer' : 'Show all ' + b.getAttribute('data-n') + ' reads';
          layout(pile);
          return;
        }
        var scroller = inner.parentNode, mid = (scroller.scrollLeft + scroller.clientWidth / 2) / inner.offsetWidth;
        zoom = act === 'fit' ? 1 : Math.min(64, Math.max(1, act === 'in' ? zoom * 2 : zoom / 2));
        inner.style.width = zoom * 100 + '%';
        scroller.scrollLeft = mid * inner.offsetWidth - scroller.clientWidth / 2;
      });
    });
  });

  // Calls table: a header click sorts (again: reverses); the checkbox keeps flagged/affected rows.
  var table = doc.querySelector('table.calls');
  if (!table) return;
  var body = table.tBodies[0];
  function key(row, i) {
    var cell = row.cells[i], v = cell.getAttribute('data-v');
    return v === null ? cell.textContent.trim().toLowerCase() : parseFloat(v);
  }
  all('th', table).forEach(function (th, i) {
    var b = doc.createElement('button');
    b.type = 'button';
    b.textContent = th.textContent;
    b.setAttribute('aria-label', 'Sort by ' + th.textContent);
    th.textContent = '';
    th.appendChild(b);
    b.addEventListener('click', function () {
      var dir = th.getAttribute('aria-sort') === 'ascending' ? -1 : 1;
      all('th', table).forEach(function (h) { h.removeAttribute('aria-sort'); });
      th.setAttribute('aria-sort', dir > 0 ? 'ascending' : 'descending');
      all('tr', body).sort(function (a, c) {
        var x = key(a, i), y = key(c, i);
        return (x < y ? -1 : x > y ? 1 : 0) * dir;
      }).forEach(function (r) { body.appendChild(r); });
    });
  });
  var only = doc.getElementById('flagged');
  if (only) {
    only.addEventListener('change', function () {
      all('tr', body).forEach(function (r) { r.hidden = only.checked && !r.hasAttribute('data-f'); });
    });
  }
})();
