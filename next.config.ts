import type { NextConfig } from "next";

// GitHub Pages serves this project from https://<user>.github.io/<repo>/, so the
// export needs the repository name as a path prefix. Next rejects a basePath
// with a trailing slash, which is what a user/org Pages site reports.
const rawBasePath = process.env.PAGES_BASE_PATH ?? "";
const basePath = rawBasePath === "/" ? "" : rawBasePath.replace(/\/$/, "");

const nextConfig: NextConfig = {
  output: "export",
  basePath,
  trailingSlash: true,
  images: { unoptimized: true },
  // Exposed so that URLs Next does not rewrite itself (metadata icons) can be
  // prefixed by hand.
  env: { NEXT_PUBLIC_BASE_PATH: basePath },
};

export default nextConfig;
