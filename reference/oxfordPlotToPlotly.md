# Interactive Oxford plots

Converts an Oxford plot made by
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md)
to an interactive plot of the plotly package, in which one can zoom and
pan, and read the coordinates of an alignment by pointing at it.

## Usage

``` r
oxfordPlotToPlotly(p, webgl = TRUE, tooltip = "text", coordinates = TRUE, ...)
```

## Arguments

- p:

  A plot made by
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md).

- webgl:

  Draw the alignments with WebGL (`TRUE`, the default) or as vector
  graphics (SVG, `FALSE`). See the limits of each below.

- tooltip:

  The aesthetics to display when the pointer is on an alignment, passed
  to `ggplotly()`. The default, `text`, is the coordinates of the
  alignment. `c("text", "colour")` adds the variable that gives the
  colour, and `all` also adds the coordinates in the plot.

- coordinates:

  Show positions on the axes when zooming in shows the names of fewer
  than two sequences (`TRUE`, the default, if the htmlwidgets package is
  installed), or only the names (`FALSE`).

- ...:

  Other arguments passed to `ggplotly()`, such as `width` and `height`.

## Value

A `plotly` object, which is displayed when printed, and can be further
modified with the functions of the plotly package, for instance
`plotly::layout()`, or saved in an HTML file with
[`htmlwidgets::saveWidget()`](https://rdrr.io/pkg/htmlwidgets/man/saveWidget.html).

## Details

The conversion is done by
[`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).
Alone, it loses the names of the sequences and the lines between them,
because it translates neither the secondary axes of a plot nor the axis
breaks that have no label. This function restores both. The names are
written at the middle of each sequence, followed by `(-)` for the
*query* sequences that the plot reverse-complemented. The lines are
drawn in the colour and width of the grid lines of the plot, or not
drawn when its theme has no grid. An axis whose scale was replaced, for
instance with `scale_x_continuous()` to show coordinates, is left as
`ggplotly()` made it.

When zooming in, the names of the sequences go out of view. Therefore,
by default (`coordinates = TRUE`), once fewer than two of them are in
view the axes show positions instead, such as `chr1 12.5 Mb`, at round
values of the coordinates of the object from which the plot was made. On
a reverse-complemented *query* sequence they are followed by `(-)`, and
decrease along the axis. The names come back when zooming out. These
positions are computed by the web browser each time the view changes,
with JavaScript added to the plot by
[`htmlwidgets::onRender()`](https://rdrr.io/pkg/htmlwidgets/man/onRender.html);
they are not shown in static exports of the plot made without a web
browser.

The text displayed when the pointer is on an alignment gives its
coordinates in the object from which the plot was made: the *target*
range with its strand, then the *query* range. These are not the
coordinates of the plot, in which the sequences are concatenated. In
particular, an alignment on a reverse-complemented *query* sequence is
drawn and coloured as on the strand opposite to the one of its text.

## Limits

- The name of a sequence is displayed only while the middle of the
  sequence is in view. With `coordinates = FALSE`, after zooming in
  further, point at an alignment to know where the view is.

- The text of an alignment is displayed when the pointer is near one of
  its two ends (20 pixels by default), and not along its line.

- With WebGL (`webgl = TRUE`), a web page can display only a few plots
  (4 to 8 according to the documentation of plotly), because web
  browsers limit the number of WebGL contexts per page. In a document
  with more plots, use `webgl = FALSE`.

- Without WebGL (`webgl = FALSE`), the alignments shorter than about one
  pixel are not drawn: at the scale of whole genomes the plot can be
  empty until one zooms in, and each redraw takes longer.

- Plots coloured by score (`col = "score"` in
  [`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md))
  are converted to one set of lines per distinct score, which takes a
  long time beyond a few thousand alignments. Colour large objects by
  `strand` or by `seqnames`.

## See also

Other plot functions:
[`addAdjacencies()`](https://oist.github.io/GenomicBreaks/reference/addAdjacencies.md),
[`bp_heatmap()`](https://oist.github.io/GenomicBreaks/reference/bp_heatmap.md),
[`bp_pair_analysis()`](https://oist.github.io/GenomicBreaks/reference/bp_pair_analysis.md),
[`feature_coverage()`](https://oist.github.io/GenomicBreaks/reference/feature_coverage.md),
[`highlightRegions()`](https://oist.github.io/GenomicBreaks/reference/highlightRegions.md),
[`makeOxfordPlots()`](https://oist.github.io/GenomicBreaks/reference/makeOxfordPlots.md),
[`makeParallelPlot()`](https://oist.github.io/GenomicBreaks/reference/makeParallelPlot.md),
[`plotApairOfChrs()`](https://oist.github.io/GenomicBreaks/reference/plotApairOfChrs.md),
[`svTypeOfAlignments()`](https://oist.github.io/GenomicBreaks/reference/svTypeOfAlignments.md)

## Author

Claude Fable 5.2 (Anthropic), prompted by Charles Plessy

## Examples

``` r
# chrQ2 is reverse-complemented in the plot: the text of its alignments
# gives their coordinates in the original orientation.
gb <- permutationVectorToGBreaks(c(1, 2, 3, -8, 5, 6, 7, -4), qsplit = c(3, 5))
makeOxfordPlots(gb) |> oxfordPlotToPlotly()

{"x":{"data":[{"x":[100,189,null,200,289,null,300,389,null,400,489,null,800,889],"y":[100,189,null,200,289,null,300,389,null,412,501,null,812,901],"text":["chrT1:100-189:+<br>chrQ1:100-189","chrT1:100-189:+<br>chrQ1:100-189",null,"chrT1:200-289:+<br>chrQ1:200-289","chrT1:200-289:+<br>chrQ1:200-289",null,"chrT1:300-389:+<br>chrQ1:300-389","chrT1:300-389:+<br>chrQ1:300-389",null,"chrT1:400-489:-<br>chrQ2:500-589","chrT1:400-489:-<br>chrQ2:500-589",null,"chrT1:800-889:-<br>chrQ2:100-189","chrT1:800-889:-<br>chrQ2:100-189"],"type":"scattergl","mode":"lines","line":{"width":3.7795275590551185,"color":"rgba(248,118,109,1)","dash":"solid"},"name":"+","legendgroup":"+","showlegend":true,"xaxis":"x","yaxis":"y","hoverinfo":"text","frame":null},{"x":[500,589,null,600,689,null,700,789],"y":[801,712,null,701,612,null,601,512],"text":["chrT1:500-589:+<br>chrQ2:200-289","chrT1:500-589:+<br>chrQ2:200-289",null,"chrT1:600-689:+<br>chrQ2:300-389","chrT1:600-689:+<br>chrQ2:300-389",null,"chrT1:700-789:+<br>chrQ2:400-489","chrT1:700-789:+<br>chrQ2:400-489"],"type":"scattergl","mode":"lines","line":{"width":3.7795275590551185,"color":"rgba(0,191,196,1)","dash":"solid"},"name":"-","legendgroup":"-","showlegend":true,"xaxis":"x","yaxis":"y","hoverinfo":"text","frame":null}],"layout":{"margin":{"t":40.840182648401829,"r":7.3059360730593621,"b":25.570776255707766,"l":25.570776255707766},"plot_bgcolor":"rgba(255,255,255,1)","paper_bgcolor":"rgba(255,255,255,1)","font":{"color":"rgba(0,0,0,1)","family":"","size":14.611872146118724},"title":{"text":"target vs query macrosynteny plot","font":{"color":"rgba(0,0,0,1)","family":"","size":17.534246575342465},"x":0.5,"xref":"paper"},"xaxis":{"domain":[0,1],"automargin":true,"type":"linear","autorange":false,"range":[100,889],"tickmode":"array","ticktext":["chrT1"],"tickvals":[450],"categoryorder":"array","categoryarray":[],"nticks":null,"ticks":"outside","tickcolor":"rgba(51,51,51,1)","ticklen":3.6529680365296811,"tickwidth":0.66417600664176002,"showticklabels":true,"tickfont":{"color":"rgba(77,77,77,1)","family":"","size":11.68949771689498},"tickangle":"auto","showline":false,"linecolor":null,"linewidth":0,"showgrid":false,"gridcolor":"rgba(235,235,235,1)","gridwidth":0.66417600664176002,"zeroline":false,"anchor":"y","title":{"text":"chrT1","font":{"color":"rgba(0,0,0,1)","family":"","size":14.611872146118724}},"scaleanchor":"y","scaleratio":1,"hoverformat":".2f"},"yaxis":{"domain":[0,1],"automargin":true,"type":"linear","autorange":false,"range":[100,901],"tickmode":"array","ticktext":["chrQ1<span style=\"visibility:hidden\"> (-)<\/span>","chrQ2 (-)"],"tickvals":[200,700],"categoryorder":"array","categoryarray":[],"nticks":null,"ticks":"outside","tickcolor":"rgba(51,51,51,1)","ticklen":3.6529680365296811,"tickwidth":0.66417600664176002,"showticklabels":true,"tickfont":{"color":"rgba(77,77,77,1)","family":"","size":11.68949771689498},"tickangle":-0,"showline":false,"linecolor":null,"linewidth":0,"showgrid":false,"gridcolor":"rgba(235,235,235,1)","gridwidth":0.66417600664176002,"zeroline":false,"anchor":"x","title":{"text":"query","font":{"color":"rgba(0,0,0,1)","family":"","size":14.611872146118724}},"scaleanchor":"x","scaleratio":1,"hoverformat":".2f"},"shapes":[{"type":"rect","fillcolor":"rgba(255,255,255,1)","line":{"color":"rgba(51,51,51,1)","width":0.66417600664176002,"linetype":"solid"},"yref":"paper","xref":"paper","layer":"below","x0":0,"x1":1,"y0":0,"y1":1},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"x","x0":0,"x1":0,"yref":"paper","y0":0,"y1":1},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"x","x0":900,"x1":900,"yref":"paper","y0":0,"y1":1},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"paper","x0":0,"x1":1,"yref":"y","y0":0,"y1":0},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"paper","x0":0,"x1":1,"yref":"y","y0":400,"y1":400},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"paper","x0":0,"x1":1,"yref":"y","y0":1000,"y1":1000}],"showlegend":true,"legend":{"bgcolor":"rgba(255,255,255,1)","bordercolor":"transparent","borderwidth":1.8897637795275593,"font":{"color":"rgba(0,0,0,1)","family":"","size":11.68949771689498},"title":{"text":"strand","font":{"color":"rgba(0,0,0,1)","family":"","size":14.611872146118724}}},"hovermode":"closest","barmode":"relative"},"config":{"doubleClick":"reset","modeBarButtonsToAdd":["hoverclosest","hovercompare"],"showSendToCloud":false},"source":"A","attrs":{"1ca51eed35eb":{"x":{},"y":{},"xend":{},"yend":{},"text":{},"colour":{},"type":"scatter"}},"cur_data":"1ca51eed35eb","visdat":{"1ca51eed35eb":["function (y) ","x"]},"highlight":{"on":"plotly_click","persistent":false,"dynamic":false,"selectize":false,"opacityDim":0.20000000000000001,"selected":{"opacity":1},"debounce":0},"shinyEvents":["plotly_hover","plotly_click","plotly_selected","plotly_relayout","plotly_brushed","plotly_brushing","plotly_clickannotation","plotly_doubleclick","plotly_deselect","plotly_afterplot","plotly_sunburstclick"],"base_url":"https://plot.ly"},"evals":[],"jsHooks":{"render":[{"code":"\nfunction(el, x, axes) {\n  function niceStep(span) {\n    var raw = span / 4;\n    var magnitude = Math.pow(10, Math.floor(Math.log10(raw)));\n    var f = raw / magnitude;\n    var step = (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * magnitude;\n    return Math.max(1, step);\n  }\n  function position(k, step) {\n    if (step >= 1000) {\n      var digits = Math.max(0, Math.ceil(-Math.log10(step / 1e6) - 1e-9));\n      return (k / 1e6).toFixed(digits) + ' Mb';\n    }\n    return Math.round(k).toLocaleString('en-US');\n  }\n  function ticks(axis, range) {\n    var a = Math.min(range[0], range[1]), b = Math.max(range[0], range[1]);\n    var n = axis.name.length, names = 0, i;\n    for (i = 0; i < n; i++)\n      if (axis.mids[i] >= a && axis.mids[i] <= b) names++;\n    if (names >= 2) return {vals: axis.mids, text: axis.text};\n    var step = niceStep(b - a), found = [];\n    for (i = 0; i < n; i++) {\n      var start = axis.bounds[i], len = axis.bounds[i + 1] - start;\n      var lo = Math.max(a, start), hi = Math.min(b, start + len);\n      if (lo > hi) continue;\n      var flipped = axis.flipped[i];\n      var o1 = flipped ? len - (lo - start) + 1 : lo - start;\n      var o2 = flipped ? len - (hi - start) + 1 : hi - start;\n      var kmax = Math.max(o1, o2);\n      for (var k = Math.ceil(Math.min(o1, o2) / step) * step; k <= kmax; k += step) {\n        var u = flipped ? len - k + 1 : k;\n        found.push([start + u, axis.name[i] + ' ' + position(k, step) + (flipped ? ' (-)' : '')]);\n      }\n    }\n    found.sort(function(p, q) { return p[0] - q[0]; });\n    var vals = [], text = [];\n    for (i = 0; i < found.length; i++) {\n      if (vals.length > 0 && found[i][0] - vals[vals.length - 1] < step / 2) continue;\n      vals.push(found[i][0]);\n      text.push(found[i][1]);\n    }\n    return {vals: vals, text: text};\n  }\n  var updating = false;\n  function update() {\n    var layout = el._fullLayout, change = {}, changed = false;\n    ['xaxis', 'yaxis'].forEach(function(name) {\n      if (!axes[name] || !layout[name]) return;\n      var t = ticks(axes[name], layout[name].range);\n      var now = layout[name].ticktext || [];\n      if (now.length === t.text.length && now.every(function(s, j) { return s === t.text[j]; })) return;\n      change[name + '.tickvals'] = t.vals;\n      change[name + '.ticktext'] = t.text;\n      changed = true;\n    });\n    if (!changed) return;\n    updating = true;\n    Plotly.relayout(el, change).then(\n      function() { updating = false; },\n      function() { updating = false; });\n  }\n  el.on('plotly_relayout', function(event) {\n    if (updating) return;\n    var keys = Object.keys(event || {});\n    if (keys.some(function(key) { return /range|autorange/.test(key); })) update();\n  });\n  update();\n}\n","data":{"xaxis":{"bounds":[0,900],"name":["chrT1"],"flipped":[false],"mids":[450],"text":["chrT1"]},"yaxis":{"bounds":[0,400,1000],"name":["chrQ1","chrQ2"],"flipped":[false,true],"mids":[200,700],"text":["chrQ1<span style=\"visibility:hidden\"> (-)<\/span>","chrQ2 (-)"]}}}]}}
# The plot can be modified before the conversion, and drawn without WebGL.
p <- makeOxfordPlots(exampleTranslocation, col = "seqnames") + ggplot2::theme_bw()
oxfordPlotToPlotly(p, webgl = FALSE)

{"x":{"data":[{"x":[100,200,null,201,300,null,301,400],"y":[100,200,null,801,900,null,301,400],"text":["chrA:100-200:+<br>chrB:100-200","chrA:100-200:+<br>chrB:100-200",null,"chrA:201-300:+<br>chrC:201-300","chrA:201-300:+<br>chrC:201-300",null,"chrA:301-400:+<br>chrB:301-400","chrA:301-400:+<br>chrB:301-400"],"type":"scatter","mode":"lines","line":{"width":3.7795275590551185,"color":"rgba(248,118,109,1)","dash":"solid"},"hoveron":"points","name":"chrA","legendgroup":"chrA","showlegend":true,"xaxis":"x","yaxis":"y","hoverinfo":"text","frame":null}],"layout":{"margin":{"t":40.840182648401829,"r":7.3059360730593621,"b":25.570776255707766,"l":25.570776255707766},"plot_bgcolor":"rgba(255,255,255,1)","paper_bgcolor":"rgba(255,255,255,1)","font":{"color":"rgba(0,0,0,1)","family":"","size":14.611872146118724},"title":{"text":"target vs query macrosynteny plot","font":{"color":"rgba(0,0,0,1)","family":"","size":17.534246575342465},"x":0,"xref":"paper"},"xaxis":{"domain":[0,1],"automargin":true,"type":"linear","autorange":false,"range":[100,400],"tickmode":"array","ticktext":["chrA"],"tickvals":[300],"categoryorder":"array","categoryarray":[],"nticks":null,"ticks":"outside","tickcolor":"rgba(51,51,51,1)","ticklen":3.6529680365296811,"tickwidth":0.66417600664176002,"showticklabels":true,"tickfont":{"color":"rgba(77,77,77,1)","family":"","size":11.68949771689498},"tickangle":"auto","showline":false,"linecolor":null,"linewidth":0,"showgrid":false,"gridcolor":"rgba(235,235,235,1)","gridwidth":0.66417600664176002,"zeroline":false,"anchor":"y","title":{"text":"chrA","font":{"color":"rgba(0,0,0,1)","family":"","size":14.611872146118724}},"scaleanchor":"y","scaleratio":1,"hoverformat":".2f"},"yaxis":{"domain":[0,1],"automargin":true,"type":"linear","autorange":false,"range":[100,900],"tickmode":"array","ticktext":["chrB","chrC"],"tickvals":[300,900],"categoryorder":"array","categoryarray":[],"nticks":null,"ticks":"outside","tickcolor":"rgba(51,51,51,1)","ticklen":3.6529680365296811,"tickwidth":0.66417600664176002,"showticklabels":true,"tickfont":{"color":"rgba(77,77,77,1)","family":"","size":11.68949771689498},"tickangle":-0,"showline":false,"linecolor":null,"linewidth":0,"showgrid":false,"gridcolor":"rgba(235,235,235,1)","gridwidth":0.66417600664176002,"zeroline":false,"anchor":"x","title":{"text":"query","font":{"color":"rgba(0,0,0,1)","family":"","size":14.611872146118724}},"scaleanchor":"x","scaleratio":1,"hoverformat":".2f"},"shapes":[{"type":"rect","fillcolor":"rgba(255,255,255,1)","line":{"color":"rgba(51,51,51,1)","width":0.66417600664176002,"linetype":"solid"},"yref":"paper","xref":"paper","layer":"below","x0":0,"x1":1,"y0":0,"y1":1},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"x","x0":0,"x1":0,"yref":"paper","y0":0,"y1":1},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"x","x0":600,"x1":600,"yref":"paper","y0":0,"y1":1},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"paper","x0":0,"x1":1,"yref":"y","y0":0,"y1":0},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"paper","x0":0,"x1":1,"yref":"y","y0":600,"y1":600},{"type":"line","layer":"below","line":{"color":"rgba(235,235,235,1)","width":0.66417600664176002},"xref":"paper","x0":0,"x1":1,"yref":"y","y0":1200,"y1":1200}],"showlegend":true,"legend":{"bgcolor":"rgba(255,255,255,1)","bordercolor":"transparent","borderwidth":1.8897637795275593,"font":{"color":"rgba(0,0,0,1)","family":"","size":11.68949771689498},"title":{"text":"seqnames","font":{"color":"rgba(0,0,0,1)","family":"","size":14.611872146118724}}},"hovermode":"closest","barmode":"relative"},"config":{"doubleClick":"reset","modeBarButtonsToAdd":["hoverclosest","hovercompare"],"showSendToCloud":false},"source":"A","attrs":{"1ca525972ebf":{"x":{},"y":{},"xend":{},"yend":{},"text":{},"colour":{},"type":"scatter"}},"cur_data":"1ca525972ebf","visdat":{"1ca525972ebf":["function (y) ","x"]},"highlight":{"on":"plotly_click","persistent":false,"dynamic":false,"selectize":false,"opacityDim":0.20000000000000001,"selected":{"opacity":1},"debounce":0},"shinyEvents":["plotly_hover","plotly_click","plotly_selected","plotly_relayout","plotly_brushed","plotly_brushing","plotly_clickannotation","plotly_doubleclick","plotly_deselect","plotly_afterplot","plotly_sunburstclick"],"base_url":"https://plot.ly"},"evals":[],"jsHooks":{"render":[{"code":"\nfunction(el, x, axes) {\n  function niceStep(span) {\n    var raw = span / 4;\n    var magnitude = Math.pow(10, Math.floor(Math.log10(raw)));\n    var f = raw / magnitude;\n    var step = (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * magnitude;\n    return Math.max(1, step);\n  }\n  function position(k, step) {\n    if (step >= 1000) {\n      var digits = Math.max(0, Math.ceil(-Math.log10(step / 1e6) - 1e-9));\n      return (k / 1e6).toFixed(digits) + ' Mb';\n    }\n    return Math.round(k).toLocaleString('en-US');\n  }\n  function ticks(axis, range) {\n    var a = Math.min(range[0], range[1]), b = Math.max(range[0], range[1]);\n    var n = axis.name.length, names = 0, i;\n    for (i = 0; i < n; i++)\n      if (axis.mids[i] >= a && axis.mids[i] <= b) names++;\n    if (names >= 2) return {vals: axis.mids, text: axis.text};\n    var step = niceStep(b - a), found = [];\n    for (i = 0; i < n; i++) {\n      var start = axis.bounds[i], len = axis.bounds[i + 1] - start;\n      var lo = Math.max(a, start), hi = Math.min(b, start + len);\n      if (lo > hi) continue;\n      var flipped = axis.flipped[i];\n      var o1 = flipped ? len - (lo - start) + 1 : lo - start;\n      var o2 = flipped ? len - (hi - start) + 1 : hi - start;\n      var kmax = Math.max(o1, o2);\n      for (var k = Math.ceil(Math.min(o1, o2) / step) * step; k <= kmax; k += step) {\n        var u = flipped ? len - k + 1 : k;\n        found.push([start + u, axis.name[i] + ' ' + position(k, step) + (flipped ? ' (-)' : '')]);\n      }\n    }\n    found.sort(function(p, q) { return p[0] - q[0]; });\n    var vals = [], text = [];\n    for (i = 0; i < found.length; i++) {\n      if (vals.length > 0 && found[i][0] - vals[vals.length - 1] < step / 2) continue;\n      vals.push(found[i][0]);\n      text.push(found[i][1]);\n    }\n    return {vals: vals, text: text};\n  }\n  var updating = false;\n  function update() {\n    var layout = el._fullLayout, change = {}, changed = false;\n    ['xaxis', 'yaxis'].forEach(function(name) {\n      if (!axes[name] || !layout[name]) return;\n      var t = ticks(axes[name], layout[name].range);\n      var now = layout[name].ticktext || [];\n      if (now.length === t.text.length && now.every(function(s, j) { return s === t.text[j]; })) return;\n      change[name + '.tickvals'] = t.vals;\n      change[name + '.ticktext'] = t.text;\n      changed = true;\n    });\n    if (!changed) return;\n    updating = true;\n    Plotly.relayout(el, change).then(\n      function() { updating = false; },\n      function() { updating = false; });\n  }\n  el.on('plotly_relayout', function(event) {\n    if (updating) return;\n    var keys = Object.keys(event || {});\n    if (keys.some(function(key) { return /range|autorange/.test(key); })) update();\n  });\n  update();\n}\n","data":{"xaxis":{"bounds":[0,600],"name":["chrA"],"flipped":[false],"mids":[300],"text":["chrA"]},"yaxis":{"bounds":[0,600,1200],"name":["chrB","chrC"],"flipped":[false,false],"mids":[300,900],"text":["chrB","chrC"]}}}]}}
```
