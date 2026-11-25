/* RadonChain — i18n runtime.
 *
 * English is the default language; Japanese is selectable at runtime.
 * Catalogues live in /static/i18n/<locale>.json and share the same key set
 * (enforced by tests/test_i18n.py). Static markup is translated through
 * data-i18n* attributes, dynamic strings through t().
 */
'use strict';

const I18N = (() => {
  const STORAGE_KEY = 'radonchain.locale';
  const SUPPORTED = ['en', 'ja'];
  const DEFAULT = 'en';
  const HTML_TAGS = { en: 'en', ja: 'ja' };

  let locale = DEFAULT;
  let dicts = {};

  function stored() {
    try {
      const v = localStorage.getItem(STORAGE_KEY);
      return SUPPORTED.includes(v) ? v : null;
    } catch (e) {
      return null;
    }
  }

  async function load(code) {
    if (dicts[code]) return dicts[code];
    const res = await fetch(`/static/i18n/${code}.json`, { cache: 'no-cache' });
    if (!res.ok) throw new Error(`i18n: cannot load ${code} (HTTP ${res.status})`);
    dicts[code] = await res.json();
    return dicts[code];
  }

  function t(key, vars) {
    const d = dicts[locale] || {};
    const fallback = dicts[DEFAULT] || {};
    let s = d[key];
    if (s === undefined) s = fallback[key];
    if (s === undefined) return key;
    if (vars) {
      s = s.replace(/\{(\w+)\}/g, (m, name) => (vars[name] === undefined ? m : String(vars[name])));
    }
    return s;
  }

  /** Locale tag for Intl / toLocaleString. */
  function tag() {
    return locale === 'ja' ? 'ja-JP' : 'en-US';
  }

  function applyStatic(root = document) {
    for (const el of root.querySelectorAll('[data-i18n]')) el.textContent = t(el.dataset.i18n);
    for (const el of root.querySelectorAll('[data-i18n-html]')) el.innerHTML = t(el.dataset.i18nHtml);
    for (const el of root.querySelectorAll('[data-i18n-title]')) el.title = t(el.dataset.i18nTitle);
    for (const el of root.querySelectorAll('[data-i18n-aria]')) el.setAttribute('aria-label', t(el.dataset.i18nAria));
    for (const el of root.querySelectorAll('[data-i18n-placeholder]')) el.placeholder = t(el.dataset.i18nPlaceholder);
    for (const el of root.querySelectorAll('[data-i18n-content]')) el.setAttribute('content', t(el.dataset.i18nContent));
    document.documentElement.lang = HTML_TAGS[locale] || locale;
    document.title = t('app.documentTitle');
    for (const b of document.querySelectorAll('#lang-seg button')) {
      b.classList.toggle('on', b.dataset.lang === locale);
      b.setAttribute('aria-pressed', b.dataset.lang === locale ? 'true' : 'false');
    }
  }

  /** Switch language: load the catalogue, translate static DOM, then let app.js rerender. */
  async function setLocale(code, { persist = true, notify = true } = {}) {
    const next = SUPPORTED.includes(code) ? code : DEFAULT;
    await load(next);
    await load(DEFAULT);
    locale = next;
    if (persist) {
      try { localStorage.setItem(STORAGE_KEY, next); } catch (e) { /* private mode */ }
    }
    applyStatic();
    if (notify) document.dispatchEvent(new CustomEvent('rc:locale', { detail: { locale: next } }));
    return next;
  }

  async function init() {
    await load(DEFAULT);
    return setLocale(stored() || DEFAULT, { persist: false, notify: false });
  }

  return {
    t, tag, setLocale, init, applyStatic,
    get locale() { return locale; },
    SUPPORTED, DEFAULT, STORAGE_KEY,
  };
})();

/** Shorthand used throughout app.js. */
const t = (key, vars) => I18N.t(key, vars);
/** Localised number formatting (`1,234.5` vs `1,234.5`). */
const fmtLocale = (v, opts) => Number(v).toLocaleString(I18N.tag(), opts);
