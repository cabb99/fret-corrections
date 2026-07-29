// Contract for the static artifact that gets published to GitHub Pages.
// The build runs before these tests (see the `test` script).
import assert from "node:assert/strict";
import test from "node:test";
import { access } from "node:fs/promises";
import { readFile } from "node:fs/promises";
import { join, resolve } from "node:path";

const OUT = resolve(import.meta.dirname, "..", "out");
const rawBasePath = process.env.PAGES_BASE_PATH ?? "";
const basePath = rawBasePath === "/" ? "" : rawBasePath.replace(/\/$/, "");

const html = await readFile(join(OUT, "index.html"), "utf8");

// Every absolute URL the page points at, minus links to other origins.
function localReferences(markup) {
  return [...markup.matchAll(/(?:src|href)="([^"]+)"/g)]
    .map((match) => match[1])
    .filter((url) => url.startsWith("/"));
}

async function exists(path) {
  try {
    await access(path);
    return true;
  } catch {
    return false;
  }
}

test("the export has an entry point at its root", async () => {
  assert.ok(await exists(join(OUT, "index.html")));
});

test("the page is prerendered, not an empty shell that needs JS to read", () => {
  assert.match(html, /Corrected FRET efficiency calculations/);
  assert.match(html, /FRET GEOMETRY EXPLORER/);
});

test("the page carries publishable metadata", () => {
  const title = html.match(/<title>([^<]*)<\/title>/)?.[1] ?? "";
  assert.ok(title.length > 0, "missing <title>");
  assert.doesNotMatch(title, /starter/i, "title is still the template default");
  assert.match(html, /<meta name="description" content="[^"]+"/);
});

// The class of bug that breaks a subdirectory deploy: a URL that Next does not
// rewrite (metadata icons, hand-written paths) still points at the site root.
test("every local reference resolves to a file in the export", async () => {
  const missing = [];
  for (const url of localReferences(html)) {
    const path = url.split(/[?#]/)[0];
    if (basePath && !path.startsWith(`${basePath}/`)) {
      missing.push(`${url} (missing base path ${basePath})`);
      continue;
    }
    const file = join(OUT, path.slice(basePath.length));
    if (!(await exists(file))) missing.push(url);
  }
  assert.deepEqual(missing, []);
});

test("a 404 page is emitted for unknown paths", async () => {
  assert.ok(await exists(join(OUT, "404.html")));
});

test("no server-rendered route leaked into the export", async () => {
  assert.ok(
    !(await exists(join(OUT, "_next", "server"))),
    "export contains a server bundle",
  );
});
