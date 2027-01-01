/**
 * The asynchronous readers load data through the browser's `FileReader`, which Node does not
 * provide. This implements the part of it that they use on top of Node's own `Blob`.
 */
class NodeFileReader extends EventTarget {
  result: ArrayBuffer | null = null;
  error: unknown = null;
  readyState = 0;
  private aborted = false;

  readAsArrayBuffer(blob: Blob) {
    this.readyState = 1;
    blob.arrayBuffer().then(
      (buffer) => {
        this.result = buffer;
        this.finish("load");
      },
      (error) => {
        this.error = error;
        this.finish("error");
      },
    );
  }

  abort() {
    this.aborted = true;
    this.readyState = 2;
  }

  private finish(type: "load" | "error") {
    if (this.aborted) return;
    this.readyState = 2;
    this.dispatchEvent(new Event(type));
    this.dispatchEvent(new Event("loadend"));
  }
}

if (typeof globalThis.FileReader === "undefined") {
  Object.assign(globalThis, { FileReader: NodeFileReader });
}
