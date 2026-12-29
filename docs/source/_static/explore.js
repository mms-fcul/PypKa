document.addEventListener("DOMContentLoaded", () => {
  const experiment = document.querySelector(".experiment");
  if (!experiment) return;
  const samples = JSON.parse(experiment.dataset.samples);
  const slider = experiment.querySelector("#ph");
  function render() {
    const ph = slider.valueAsNumber;
    const [charge, ...fractions] = samples[Math.round(ph * 4)];
    const x = 55 + ph * 510 / 14;
    document.querySelector("#reading").value = ph.toFixed(2);
    document.querySelector("#net").value = `${charge > 0 ? "+" : ""}${charge.toFixed(2)} e`;
    document.querySelector("#cursor").setAttribute("transform", `translate(${x} 0)`);
    document.querySelector("#fractions").textContent = ["Asp52", "Glu35"].map((name, i) => {
      const point = experiment.querySelector(`[data-point="${name}"]`);
      point.setAttribute("cx", x);
      point.setAttribute("cy", 215 - 160 * fractions[i]);
      const value = (fractions[i] * 100).toFixed(1) + "%";
      experiment.querySelector(`[data-value="${name}"]`).textContent = value;
      return `${name} ${value} protonated`;
    }).join(", ");
  }
  slider.addEventListener("input", render);
  render();
});
