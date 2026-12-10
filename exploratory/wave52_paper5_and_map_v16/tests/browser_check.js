try {
  function check(condition, name) {
    if (!condition) throw new Error(name);
  }

  for (const tab of tabs) {
    tab.click();
    check(document.querySelectorAll('[role="tabpanel"]:not([hidden])').length === 1, tab.id);
    check(!document.getElementById(tab.getAttribute("aria-controls")).hidden, tab.id + " target");
  }
  for (const button of pillarButtons.children) {
    document.querySelector("#tab-ledger").click();
    button.click();
    check(document.querySelector("#pillar-title").textContent === button.textContent, "pillar content");
    check(button.getAttribute("aria-pressed") === "true", "pillar state");
  }
  document.querySelector("#tab-predictions").click();
  for (const option of probe.options) {
    probe.value = option.value;
    probe.dispatchEvent(new Event("change"));
    const visible = [...document.querySelectorAll("#prediction-rows tr:not([hidden])")];
    check(visible.length > 0 && visible.every(row =>
      probe.value === "all" || row.dataset.family === probe.value), "prediction filter");
  }
  document.querySelector("#tab-custody").click();
  for (const [key, count] of [["all", 101], ["late", 16], ["absent", 2]]) {
    prFilter.value = key;
    prFilter.dispatchEvent(new Event("change"));
    check(document.querySelectorAll("#pr-rows tr:not([hidden])").length === count, "PR filter");
  }
  document.querySelector("#tab-custody").dispatchEvent(new KeyboardEvent("keydown", {key:"ArrowRight"}));
  check(document.activeElement.id === "tab-ledger", "keyboard navigation");
  document.querySelector("#tab-history").click();
  const cards = document.querySelectorAll(".node-card");
  check(cards.length === 252, "historic node count");
  for (const filter of document.querySelectorAll("button.chip")) {
    filter.click();
    check(filter.classList.contains("active"), "historic filter");
    check(document.querySelector(".node-card:not(.dimmed)") !== null, filter.textContent);
  }
  const first = cards[0];
  first.dispatchEvent(new KeyboardEvent("keydown", {key:"Enter"}));
  check(document.querySelector("#dTitle").textContent === first.getAttribute("aria-label"), "historic node");
  document.body.dataset.browserCheck = "passed";
} catch (error) {
  const message = document.createElement("p");
  message.id = "browser-test";
  message.textContent = error.message;
  document.body.append(message);
}
