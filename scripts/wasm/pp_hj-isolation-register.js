// The script `just wasm-notebook` puts into the head of an edit-mode page, before marimo's own:
// it makes the page cross-origin isolated on a host that does not send the two headers, with
// the service worker pp_hj-isolation.js (which says what that is for).
//
// Where the page is isolated already (its host sends the headers, or the worker has added them)
// it does nothing. Else it registers the worker and, once the worker controls the page, loads
// the page again, once: the page as the worker delivers it is isolated. It never loads the page
// twice in a row (a note in the tab's session storage, removed when the page is isolated), and
// where a browser has no service workers, refuses the registration (a private window, a
// policy) or cannot keep that note, it leaves the page as it is: the page works, and a started
// cell runs to its end. What became of it is the attribute data-pp-hj-isolation of <html>.
(() => {
  const WORKER = "pp_hj-isolation.js";
  const NOTE = "pp_hj-isolation-reloaded";
  const say = (state) => {
    document.documentElement.dataset.ppHjIsolation = state;
  };
  // the note that the page was loaded again: true or false, or null where it cannot be kept
  const note = (action) => {
    try {
      if (action === "set") sessionStorage.setItem(NOTE, "1");
      if (action === "remove") sessionStorage.removeItem(NOTE);
      return sessionStorage.getItem(NOTE) !== null;
    } catch (error) {
      return null;
    }
  };
  if (window.crossOriginIsolated) {
    note("remove");
    say(navigator.serviceWorker && navigator.serviceWorker.controller ? "by the service worker" : "by the host");
    return;
  }
  if (!window.isSecureContext || !navigator.serviceWorker) {
    say("none: no service workers here");
    return;
  }
  const reload = () => {
    const reloaded = note("read");
    if (reloaded === true) say("none: not isolated after a reload");
    else if (reloaded === null || note("set") !== true) say("none: no session storage here");
    else {
      say("reloading");
      window.location.reload();
    }
  };
  say("waiting");
  navigator.serviceWorker.register(WORKER).then((registration) => {
    if (navigator.serviceWorker.controller || registration.active) {
      // the worker is there, and this page was loaded around it
      reload();
      return;
    }
    navigator.serviceWorker.addEventListener("controllerchange", reload, { once: true });
    const worker = registration.installing || registration.waiting;
    if (worker) {
      worker.addEventListener("statechange", () => {
        if (worker.state === "redundant") say("none: the service worker did not start");
      });
    }
  }).catch(() => {
    say("none: the service worker was refused");
  });
})();
