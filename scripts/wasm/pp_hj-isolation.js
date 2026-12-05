// pp_hj-isolation.js: the service worker of the page of `just wasm-notebook` (an edit-mode page).
//
// marimo's interrupt button needs a cross-origin isolated page: only such a page may share
// memory with the worker its Python runs in. A page is isolated when its host sends
//
//     Cross-Origin-Opener-Policy: same-origin
//     Cross-Origin-Embedder-Policy: require-corp
//
// and a static host such as GitHub Pages sends neither. This worker adds the two headers to
// what the page's own host delivers, and does nothing else: it keeps no copy of anything (the
// browser's cache works as without it), it leaves requests to other hosts alone (a page with
// its runtime from a CDN gets it as before), and it has no state. The page registers it
// (the script in the head of index.html, scripts/wasm/pp_hj-isolation-register.js) and is
// loaded once more when the worker has taken over; where the host sends the headers itself
// (`just wasm-notebook-serve`), the page never registers it.
//
// A changed file is a new worker: the browser fetches this file again when the page is opened,
// and a new version takes over at once, from the page's next request on.

const HEADERS = [
  ["Cross-Origin-Opener-Policy", "same-origin"],
  ["Cross-Origin-Embedder-Policy", "require-corp"],
];

self.addEventListener("install", () => {
  self.skipWaiting();
});

self.addEventListener("activate", (event) => {
  // take over the page that registered this worker; the page then loads itself again
  event.waitUntil(self.clients.claim());
});

self.addEventListener("fetch", (event) => {
  const request = event.request;
  // only what this worker's own directory serves: the page and its files
  if (request.method !== "GET" || !request.url.startsWith(self.registration.scope)) return;
  // (a request that a browser's developer tools make, which `fetch` would refuse)
  if (request.cache === "only-if-cached" && request.mode !== "same-origin") return;
  event.respondWith(isolated(request));
});

// The host's answer with the two headers. A redirect, which the browser follows itself, and an
// answer without a status pass as they are.
async function isolated(request) {
  const response = await fetch(request);
  if (response.status === 0) return response;
  const headers = new Headers(response.headers);
  for (const [name, value] of HEADERS) headers.set(name, value);
  return new Response(response.body, { status: response.status, statusText: response.statusText, headers });
}
