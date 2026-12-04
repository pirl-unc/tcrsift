// The rendered Methods page is the source for both the reader and its export.
(() => {
  function matches(heading, form) {
    for (const field of ["origin", "assay", "species"]) {
      const choices = heading.dataset[field];
      if (choices && !choices.split(" ").includes(form.elements[field].value)) return false;
    }
    const feature = heading.dataset.feature;
    return !feature || [...form.elements.feature].some(input =>
      input.value === feature && input.checked && !input.disabled);
  }

  function markdown(node, base) {
    if (node.nodeType === Node.TEXT_NODE) return node.textContent;
    if (node.nodeType !== Node.ELEMENT_NODE || node.matches(".headerlink")) return "";
    const content = [...node.childNodes].map(child => markdown(child, base)).join("");
    switch (node.tagName) {
      case "H2": return "## " + content.trim();
      case "H3": return "### " + content.trim();
      case "STRONG": return "**" + content + "**";
      case "EM": return "*" + content + "*";
      case "CODE": return "`" + content + "`";
      case "A": {
        // Material instant navigation expands local links to the preview host.
        const localRoot = new URL("../", document.baseURI).href;
        const target = new URL(node.getAttribute("href"), document.baseURI).href;
        const href = target.startsWith(localRoot)
          ? new URL(target.slice(localRoot.length), new URL("../", base)).href
          : target;
        return "[" + content + "](" + href + ")";
      }
      case "UL":
      case "OL": return [...node.children].map((li, index) =>
        (node.tagName === "OL" ? (index + 1) + ". " : "- ") + markdown(li, base).trim()
      ).join("\n");
      default: return content;
    }
  }

  function init() {
    const form = document.getElementById("methods-controls");
    if (!form || form.dataset.ready) return;
    form.dataset.ready = "true";
    const article = form.closest("article");
    const sections = [];
    let current;
    for (const element of article.children) {
      if (element.matches("h2, h3")) {
        current = { heading: element, nodes: [] };
        sections.push(current);
      }
      if (current) current.nodes.push(element);
    }
    const tocLinks = [...document.querySelectorAll(".md-nav--secondary a[href]")];
    const features = [...form.elements.feature];

    function update() {
      form.elements.origin.disabled = form.elements.assay.value !== "fresh";
      for (const input of features) {
        const section = sections.find(({heading}) => heading.dataset.feature === input.value);
        const assays = section.heading.dataset.assay?.split(" ");
        input.disabled = !!assays && !assays.includes(form.elements.assay.value);
      }
      let parentVisible = true;
      for (const section of sections) {
        const {heading, nodes} = section;
        const valid = matches(heading, form);
        if (heading.tagName === "H2") parentVisible = valid;
        let show = parentVisible && valid;
        if (heading.id === "optional-evidence") {
          show = features.some(input => input.checked && !input.disabled && input.value !== "sorted");
        }
        for (const node of nodes) node.hidden = !show;
        for (const link of tocLinks) {
          if (link.hash === "#" + heading.id) link.closest("li").hidden = !show;
        }
      }
    }

    // Keep bookmarks into the original full methods usable on first entry.
    const target = document.getElementById(location.hash.slice(1));
    if (target && sections.some(section => section.heading === target)) {
      const parent = sections.slice(0, sections.findIndex(s => s.heading === target) + 1)
        .filter(s => s.heading.tagName === "H2").pop();
      for (const heading of [parent.heading, target]) {
        for (const field of ["origin", "assay", "species"]) {
          if (heading.dataset[field] && !heading.dataset[field].split(" ").includes(form.elements[field].value)) {
            form.elements[field].value = heading.dataset[field].split(" ")[0];
          }
        }
        if (heading.dataset.feature) {
          features.find(input => input.value === heading.dataset.feature).checked = true;
        }
      }
    }
    form.addEventListener("change", update);
    form.addEventListener("submit", event => event.preventDefault());
    form.querySelector("#methods-export").addEventListener("click", () => {
      const selections = ["origin", "assay", "species"]
        .filter(field => !form.elements[field].disabled)
        .map(field => form.elements[field].selectedOptions[0].textContent.trim());
      const active = features.filter(i => i.checked && !i.disabled)
        .map(i => i.parentElement.textContent.trim());
      const base = document.querySelector("link[rel='canonical']")?.href || location.href;
      const paragraphs = sections.flatMap(s => s.nodes).filter(node => !node.hidden)
        .map(node => markdown(node, base).trim()).filter(Boolean);
      const lines = ["# TCRsift methods for clonotype selection", selections.join(" · "),
        "Optional features: " + (active.join(", ") || "none"),
        "These are documented defaults. Record the installed version and actual settings used in the analysis.",
        ...paragraphs];
      const blob = new Blob([lines.join("\n\n") + "\n"], {type: "text/markdown;charset=utf-8"});
      const href = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = href;
      const suffix = form.elements.origin.disabled
        ? form.elements.assay.value
        : form.elements.origin.value + "-" + form.elements.assay.value;
      a.download = "tcrsift-methods-" + suffix + ".md";
      document.body.append(a);
      a.click();
      a.remove();
      setTimeout(() => URL.revokeObjectURL(href), 1000);
    });
    update();
    form.hidden = false;
  }
  if (typeof document$ !== "undefined") document$.subscribe(init);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
