/* Theme: saved choice first, then the system setting.
   Loaded synchronously in <head> so the class is set before first paint (no flash). */
(() => {
  const root = document.documentElement;
  const mq = matchMedia('(prefers-color-scheme: dark)');
  const saved = () => { try { return localStorage.getItem('theme'); } catch { return null; } };
  let dark = saved() ? saved() === 'dark' : mq.matches;

  const apply = () => {
    root.classList.toggle('dark-theme', dark);
    document.getElementById('theme')?.setAttribute('aria-checked', dark);
    document.querySelector('meta[name="theme-color"]')?.setAttribute('content', dark ? '#0F1411' : '#FFFFFF');
  };

  apply();
  mq.addEventListener('change', e => { if (!saved()) { dark = e.matches; apply(); } });

  document.addEventListener('DOMContentLoaded', () => {
    const toggle = document.getElementById('theme');
    apply();
    toggle.addEventListener('click', () => {
      dark = !dark;
      try { localStorage.setItem('theme', dark ? 'dark' : 'light'); } catch { /* storage blocked */ }
      apply();
    });
    /* animate the toggle only after the first paint, so the saved theme doesn't animate on load */
    requestAnimationFrame(() => requestAnimationFrame(() => toggle.classList.add('ready')));
  });
})();
