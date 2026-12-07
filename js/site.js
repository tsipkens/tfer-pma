/* Page behaviour: mobile sidebar menu and highlighting of the section being read. */
(() => {
  const $ = id => document.getElementById(id);
  const drawer = $('drawer'), scrim = $('scrim'), openBtn = $('menuBtn'), closeBtn = $('menuClose');

  /* ---------- sidebar menu (small screens) ---------- */
  const setMenu = open => {
    drawer.classList.toggle('open', open);
    scrim.classList.toggle('show', open);
    drawer.toggleAttribute('inert', !open);
    openBtn.setAttribute('aria-expanded', open);
    document.body.classList.toggle('no-scroll', open);
    (open ? closeBtn : openBtn).focus({ preventScroll: true });
  };
  const isOpen = () => drawer.classList.contains('open');

  openBtn.addEventListener('click', () => setMenu(true));
  [closeBtn, scrim].forEach(n => n.addEventListener('click', () => setMenu(false)));
  drawer.addEventListener('click', e => { if (e.target.closest('a')) setMenu(false); });
  document.addEventListener('keydown', e => { if (e.key === 'Escape' && isOpen()) setMenu(false); });
  matchMedia('(min-width: 761px)').addEventListener('change', e => { if (e.matches && isOpen()) setMenu(false); });

  /* ---------- scroll spy ---------- */
  const links = [...document.querySelectorAll('[data-nav]')];
  const sections = [...new Set(links.map(a => a.dataset.nav))].map($);
  let queued = false;

  const spy = () => {
    queued = false;
    const line = innerHeight * 0.4;
    const current = sections.filter(s => s.getBoundingClientRect().top < line).pop()?.id;
    links.forEach(a => a.classList.toggle('current', a.dataset.nav === current));
  };

  addEventListener('scroll', () => { if (!queued) { queued = true; requestAnimationFrame(spy); } }, { passive: true });
  spy();
})();
