import { fileURLToPath } from "node:url";
import { defineConfig } from "vitest/config";
import wasm from "vite-plugin-wasm";

// Kept apart from `vite.config.js` so that the tests do not run the library build plugins.
export default defineConfig({
  plugins: [wasm()],
  resolve: {
    alias: {
      // The plugin serves its helper from this virtual path. It has no drive letter, so Vitest
      // cannot turn it into a valid file URL on Windows. Use a real file instead.
      "/__vite-plugin-wasm-helper": fileURLToPath(new URL("./tests/wasm_helper.js", import.meta.url)),
    },
  },
  test: {
    environment: "node",
    include: ["tests/**/*.test.ts"],
    setupFiles: ["tests/setup.ts"],
    // The bindings log at debug level. Only show that output for tests that fail.
    silent: "passed-only",
  },
});
