{% comment %}
PBMC10K figures and numbers of some memberships, from _data/pbmc10k.json (written by _scripts/pbmc10k/collect_figures.py).
  run:       pca (the gex PCA) or lsi (the atac LSI): the embedding the methods ran on
  methods:   comma-separated method names, e.g. "seacells,hmetacells"
  placement: knn (the pipeline's default), mean or transform: where the figures put each metacell
  compare:   true to show the methods side by side in one figure instead of one figure each
{% endcomment %}
{%- assign data = site.data.pbmc10k.runs[include.run] -%}
{%- assign methods = include.methods | split: "," -%}
{%- assign placement = include.placement | default: "knn" -%}
{%- if data %}
{% if include.compare %}
![PBMC10K metacells on the {{ include.run }} UMAP, methods side by side, placed by {{ placement }}, coloured by CellTypist label]({{ data.figures[placement].compare | relative_url }})
{% else %}{% for method in methods %}
![PBMC10K {{ method }} metacells on the {{ include.run }} UMAP, placed by {{ placement }}, coloured by CellTypist label]({{ data.figures[placement][method] | relative_url }})
{% endfor %}{% endif %}
| Method | Metacells | Cells: median (range) | Purity | Compactness | Separation |
|---|---|---|---|---|---|
{% for method in methods %}{% assign m = data.methods[method] %}| {{ method }} | {{ m.n_metacells }} | {{ m.size.median | round }} ({{ m.size.min }}–{{ m.size.max }}) | {{ m.purity | round: 3 }} | {{ m.compactness | round: 3 }} | {{ m.separation | round: 2 }} |
{% endfor %}
Purity, compactness and separation are medians over the metacells ([Evaluation]({{ '/methods/evaluation/' | relative_url }})).
Runtime of each method's task on {% include num.html n=site.data.pbmc10k.n_obs %} cells:
{% for method in methods %}{% assign m = data.methods[method] %}{{ method }} {{ m.runtime_s | round }} s ({{ m.device | upcase }}){% unless forloop.last %}, {% endunless %}{% endfor %}.
{% else %}
*The PBMC10K figures come from `docs/_scripts/pbmc10k/run.sh`, which has not been run for this build.*
{% endif -%}
