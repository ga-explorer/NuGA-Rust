// Loads the NuGA WebAssembly module that build.mjs embedded in the page, then re-exports the
// whole @nuga/core API. In your page:  import { loadNuga, Space, Cga } from "../src/nuga";
//                                        await loadNuga();
import { initNuga } from "@nuga/core";
export * from "@nuga/core";

declare const NUGA_WASM_GZ_BASE64: string;

let loading: Promise<void> | null = null;

/** Decode and start the embedded WebAssembly (about 50 ms). Safe to call more than once. */
export function loadNuga(): Promise<void> {
  if (!loading) {
    loading = (async () => {
      const gz = Uint8Array.from(atob(NUGA_WASM_GZ_BASE64), (c) => c.charCodeAt(0));
      const stream = new Blob([gz]).stream().pipeThrough(new DecompressionStream("gzip"));
      const bytes = await new Response(stream).arrayBuffer();
      await initNuga(bytes);
    })();
  }
  return loading;
}
