/// <reference types="vitest/config" />
import { defineConfig } from "vite";

export default defineConfig({
  // Relative base so the static build works from any path (e.g. GitHub Pages).
  base: "./",
  // three.js alone is ~600 kB minified (~155 kB gzipped).
  build: { target: "es2022", chunkSizeWarningLimit: 800 },
  test: { environment: "node" },
});
