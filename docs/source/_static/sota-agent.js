(function () {
  "use strict";
  window.antics = window.antics || { event: function () {} };
  document.addEventListener("click", function (e) {
    var a = e.target && e.target.closest ? e.target.closest("a") : null;
    if (a && a.hostname && a.hostname !== location.hostname) {
      window.antics.event("Outbound Link", { url: a.href });
    }
  });

  if (typeof navigator !== "undefined" && navigator.modelContext && typeof navigator.modelContext.registerTool === "function") {
    var reg = function (tool) {
      try {
        navigator.modelContext.registerTool(tool);
      } catch (_) {}
    };
    reg({
      name: "get_eon_overview",
      description: "Return eOn atomistic kinetics documentation overview, citations, and Markdown index URLs.",
      inputSchema: { type: "object", properties: {}, additionalProperties: false },
      annotations: { readOnlyHint: true },
      execute: async function () {
        return {
          name: "eOn Documentation",
          url: "https://eondocs.org/",
          index: "https://eondocs.org/llms.txt",
          fullIndex: "https://eondocs.org/llms-full.txt",
          repository: "https://github.com/TheochemUI/eOn",
          doi: "10.5281/zenodo.18529495"
        };
      }
    });
    reg({
      name: "get_eon_index",
      description: "Fetch the eOn Markdown documentation index.",
      inputSchema: { type: "object", properties: {}, additionalProperties: false },
      annotations: { readOnlyHint: true },
      execute: async function () {
        var r = await fetch("/llms.txt");
        return await r.text();
      }
    });
  }
})();
