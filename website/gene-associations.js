function loadGeneAssociations(geneId) {
  const endpoint = "/api/v1/genes/" + encodeURIComponent(geneId);
  const pageSize = 20;

  function text(parent, tag, value) {
    const element = document.createElement(tag);
    element.textContent = value ?? "—";
    parent.appendChild(element);
    return element;
  }

  function renderRows(body, rows, fields) {
    const elements = rows.map(row => {
      const tr = document.createElement("tr");
      for (const field of fields) text(tr, "td", row[field]);
      return tr;
    });
    body.replaceChildren(...elements);
    body.closest("table").hidden = rows.length === 0;
  }

  function sourceLink(container, value) {
    container.replaceChildren();
    if (!value) {
      container.textContent = "—";
      return;
    }
    let url;
    try {
      url = new URL(value);
    } catch {
      container.textContent = value;
      return;
    }
    if (url.protocol === "https:" || url.protocol === "http:") {
      const link = text(container, "a", value);
      link.href = url.href;
      link.target = "_blank";
      link.rel = "noopener noreferrer";
    } else {
      container.textContent = value;
    }
  }

  function updatePager(pager, page) {
    pager.querySelector("[data-prev]").hidden = !page || page.offset === 0;
    pager.querySelector("[data-next]").hidden = !page?.has_more || page.offset + page.limit > 100000;
  }

  function bindPager(pager, getPage, load) {
    pager.querySelector("[data-prev]").addEventListener("click", () => {
      const page = getPage();
      load(Math.max(0, page.offset - page.limit));
    });
    pager.querySelector("[data-next]").addEventListener("click", () => {
      const page = getPage();
      load(page.offset + page.limit);
    });
  }

  function makeLoader(section, name) {
    const status = section.querySelector("[data-status]");
    const retry = section.querySelector("[data-retry]");
    const controls = section.querySelectorAll("button, input");
    let retryRequest;
    let loading = false;

    retry.addEventListener("click", () => retryRequest());
    return async function load(route, params, render) {
      if (loading) return;
      loading = true;
      controls.forEach(control => { control.disabled = true; });
      retry.hidden = true;
      status.textContent = "Loading " + name + "…";

      try {
        const response = await fetch(endpoint + route + "?" + new URLSearchParams(params));
        if (!response.ok) throw new Error("HTTP " + response.status);
        status.textContent = render(await response.json());
      } catch {
        status.textContent = "Unable to load " + name + ". Please try again.";
        retryRequest = () => load(route, params, render);
        retry.hidden = false;
      } finally {
        controls.forEach(control => { control.disabled = false; });
        loading = false;
      }
    };
  }

  function range(page, count) {
    return (page.offset + 1) + "–" + (page.offset + count);
  }

  const pan = document.getElementById("panAssociations");
  const familyPager = pan.querySelector("[data-family-pager]");
  const memberPager = pan.querySelector("[data-member-pager]");
  const familyDetails = pan.querySelector("[data-family-details]");
  const memberStatus = pan.querySelector("[data-member-status]");
  const panRows = pan.querySelector("tbody");
  const fetchPan = makeLoader(pan, "pan-gene data");
  let familyPage;
  let memberPage;

  function loadPan(familyOffset = 0, memberOffset = 0) {
    return fetchPan("/pan", {
      family_limit: 1, family_offset: familyOffset, limit: pageSize, offset: memberOffset
    }, data => {
      const family = data.families[0];
      familyPage = data.family_page;
      memberPage = family?.member_page;
      updatePager(familyPager, familyPage);
      updatePager(memberPager, memberPage);
      familyDetails.hidden = !family;
      if (!family) {
        return familyPage.offset ? "No families on this page." : "No pan-gene families found.";
      }

      pan.querySelector("[data-family-id]").textContent = family.pan_gene_id;
      pan.querySelector("[data-analysis-version]").textContent = family.analysis_version ?? "—";
      pan.querySelector("[data-member-count]").textContent = family.member_count ?? "—";
      sourceLink(pan.querySelector("[data-source]"), family.source_url);
      renderRows(panRows, family.members, [
        "member_gene_id", "model_id", "species", "material_id", "annotation_release"
      ]);
      if (family.member_data_status === "pan_member_data_unavailable") {
        memberStatus.textContent = "Member data are unavailable for this family.";
      } else if (!family.members.length) {
        memberStatus.textContent = "No members on this page.";
      } else {
        memberStatus.textContent = "Showing members " + range(memberPage, family.members.length) +
          (family.member_count == null ? "." : " of " + family.member_count + ".");
      }
      return "Family " + (familyPage.offset + 1);
    });
  }

  bindPager(familyPager, () => familyPage, offset => loadPan(offset));
  bindPager(memberPager, () => memberPage, offset => loadPan(familyPage.offset, offset));

  const ortholog = document.getElementById("orthologAssociations");
  const filters = ortholog.querySelector("form");
  const orthologPager = ortholog.querySelector("[data-ortholog-pager]");
  const orthologRows = ortholog.querySelector("tbody");
  const fetchOrthologs = makeLoader(ortholog, "orthologs");
  let orthologPage;
  let appliedFilters = {};

  function loadOrthologs(offset = 0, selectedFilters = appliedFilters) {
    return fetchOrthologs("/orthologs", {limit: pageSize, offset, ...selectedFilters}, data => {
      orthologPage = data.page;
      appliedFilters = selectedFilters;
      updatePager(orthologPager, orthologPage);
      renderRows(orthologRows, data.orthologs, [
        "target_gene_id", "species", "homology_type", "target_perc_id"
      ]);
      if (data.orthologs.length) return "Showing orthologs " + range(orthologPage, data.orthologs.length) + ".";
      if (offset) return "No orthologs on this page.";
      return Object.keys(appliedFilters).length
        ? "No orthologs match these filters."
        : "No cross-species orthologs found.";
    });
  }

  filters.addEventListener("submit", event => {
    event.preventDefault();
    const selectedFilters = {};
    for (const [name, value] of new FormData(filters)) {
      const trimmed = value.trim();
      if (trimmed) selectedFilters[name] = trimmed;
    }
    orthologPage = undefined;
    updatePager(orthologPager, orthologPage);
    renderRows(orthologRows, [], []);
    loadOrthologs(0, selectedFilters);
  });
  bindPager(orthologPager, () => orthologPage, offset => loadOrthologs(offset));

  pan.hidden = false;
  ortholog.hidden = false;
  loadPan();
  loadOrthologs();
}
