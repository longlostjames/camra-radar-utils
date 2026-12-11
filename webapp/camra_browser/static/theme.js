/* Light/dark theme toggle.
 *
 * With nothing stored the app follows the OS setting. Pressing the toggle
 * stores an explicit choice that overrides the OS until it is pressed again.
 *
 * Rendered figures are drawn server-side, so the theme is also a render
 * parameter: pages that show a plot listen for `camra:themechange` and
 * re-request the image in the matching theme.
 */
(function () {
  "use strict";

  var KEY = "camra-theme";
  var root = document.documentElement;
  var button = document.getElementById("theme-toggle");

  function stored() {
    try { return localStorage.getItem(KEY); } catch (e) { return null; }
  }

  function systemPrefersDark() {
    return window.matchMedia &&
           window.matchMedia("(prefers-color-scheme: dark)").matches;
  }

  /* The theme actually in force, whether chosen or inherited from the OS. */
  function effective() {
    var saved = stored();
    if (saved === "dark" || saved === "light") return saved;
    return systemPrefersDark() ? "dark" : "light";
  }

  window.camraTheme = effective;

  function paintButton() {
    if (!button) return;
    var now = effective();
    var icon = button.querySelector(".theme-icon");
    var text = button.querySelector(".theme-text");
    // Offer the theme you would switch *to*.
    if (icon) icon.textContent = now === "dark" ? "☀" : "☾";
    if (text) text.textContent = now === "dark" ? "Light" : "Dark";
    button.setAttribute("aria-pressed", now === "dark" ? "true" : "false");
  }

  function apply(theme, persist) {
    root.setAttribute("data-theme", theme);
    if (persist) {
      try { localStorage.setItem(KEY, theme); } catch (e) { /* ignore */ }
    }
    paintButton();
    document.dispatchEvent(
      new CustomEvent("camra:themechange", { detail: { theme: theme } })
    );
  }

  if (button) {
    button.addEventListener("click", function () {
      apply(effective() === "dark" ? "light" : "dark", true);
    });
  }

  /* Follow the OS while the user has not made an explicit choice. */
  if (window.matchMedia) {
    var query = window.matchMedia("(prefers-color-scheme: dark)");
    var onChange = function () { if (!stored()) paintButton(); };
    if (query.addEventListener) query.addEventListener("change", onChange);
    else if (query.addListener) query.addListener(onChange);
  }

  paintButton();
})();

/* Source picker: switching holding submits straight away, so the select
   behaves like the nav links beside it rather than needing a Go button.
   The noscript button in the markup covers the scripting-off case. */
(function () {
  var select = document.getElementById("source-select");
  if (!select || !select.form) return;
  select.addEventListener("change", function () { select.form.submit(); });
})();
