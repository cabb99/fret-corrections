// Serves ./out the way GitHub Pages does, including the repository path prefix,
// so a production build can be checked before it is pushed.
import { createServer } from "node:http";
import { createReadStream } from "node:fs";
import { access, stat } from "node:fs/promises";
import { extname, join, normalize, resolve } from "node:path";

const ROOT = resolve(import.meta.dirname, "..", "out");
const PORT = Number(process.env.PORT ?? 4173);
const rawBasePath = process.env.PAGES_BASE_PATH ?? "";
const basePath = rawBasePath === "/" ? "" : rawBasePath.replace(/\/$/, "");

const MIME = {
  ".css": "text/css; charset=utf-8",
  ".html": "text/html; charset=utf-8",
  ".js": "text/javascript; charset=utf-8",
  ".json": "application/json; charset=utf-8",
  ".png": "image/png",
  ".svg": "image/svg+xml",
  ".txt": "text/plain; charset=utf-8",
  ".woff2": "font/woff2",
};

async function exists(path) {
  try {
    await access(path);
    return true;
  } catch {
    return false;
  }
}

// Resolve a URL path to a file inside ROOT, refusing anything that escapes it.
async function resolveFile(pathname) {
  const relative = normalize(decodeURIComponent(pathname)).replace(
    /^(\.\.[/\\])+/,
    "",
  );
  const candidate = resolve(join(ROOT, relative));
  if (candidate !== ROOT && !candidate.startsWith(ROOT + "/")) return null;

  if (await exists(candidate)) {
    const stats = await stat(candidate);
    if (!stats.isDirectory()) return candidate;
    const index = join(candidate, "index.html");
    return (await exists(index)) ? index : null;
  }

  const asHtml = `${candidate}.html`;
  return (await exists(asHtml)) ? asHtml : null;
}

function send(response, status, file) {
  response.writeHead(status, {
    "content-type": MIME[extname(file)] ?? "application/octet-stream",
  });
  createReadStream(file).pipe(response);
}

const server = createServer(async (request, response) => {
  const { pathname } = new URL(request.url, "http://localhost");

  if (basePath && !pathname.startsWith(`${basePath}/`) && pathname !== basePath) {
    response.writeHead(302, { location: `${basePath}/` });
    response.end();
    return;
  }

  const file = await resolveFile(pathname.slice(basePath.length) || "/");
  if (file) {
    send(response, 200, file);
    return;
  }

  const notFound = join(ROOT, "404.html");
  if (await exists(notFound)) {
    send(response, 404, notFound);
    return;
  }
  response.writeHead(404, { "content-type": "text/plain" });
  response.end("Not found");
});

if (!(await exists(ROOT))) {
  console.error("No ./out directory. Run `npm run build` first.");
  process.exit(1);
}

server.listen(PORT, () => {
  console.log(`Preview: http://localhost:${PORT}${basePath}/`);
});
