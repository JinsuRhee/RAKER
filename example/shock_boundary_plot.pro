; ============================================================
; shock_boundary_plot.pro
;
; --- Z-slice method (cross-section at one z-plane) ---
;   shock_slice_boundary(sg_i, z_slice, dz_half, tokpc=tokpc)
;     → {n, x, y}  CCW-sorted closed polygon in kpc
;
;   plot_shock_boundaries, sg, z_slice, dz_half, ...
;     → draws all group boundaries as polygon overlays
;
; --- XY projection method (true outermost silhouette) ---
;   shock_projection_outline(sg_i, tokpc=tokpc, n_bins=n_bins)
;     → {n, x, y}  outermost CCW polygon of the full XY projection
;
;   plot_shock_projections, sg, ...
;     → draws all projection outlines
;
; Units
;   z_slice, dz_half  : code units  (bnd_z values are [0..1] box coords)
;   returned x,y      : kpc  (code units × tokpc)
;
; ============================================================


; ------------------------------------------------------------
; shock_slice_boundary
;
;   Slices the 3D boundary cell cloud of one shock group at z=z_slice,
;   sorts the 2D section counter-clockwise, and returns a closed polygon.
;
; INPUTS
;   sg_i    - One element of the sg[] array (raker_read_shock_group output).
;   z_slice - Z coordinate of the map plane, in code units.
;   dz_half - Half-thickness of the slice (code units).
;             Typical: half the map integration depth expressed in code units.
;             e.g.  dz_half = 50.d / tokpc   for a 100 kpc deep slice.
;
; KEYWORD INPUTS
;   tokpc   - Conversion factor: kpc per code unit  (info.unit_l / info.cgs.kpc).
;             Default: 1 (coordinates returned as-is).
;
; RETURNS
;   Structure { n:long, x:dblarr, y:dblarr }
;     n   : number of boundary cells found in slice (0 means nothing to draw)
;     x,y : CCW-sorted, polygon-closed coordinates in kpc
;           (first point repeated at end — pass directly to cgOplot)
;
; NOTES
;   The CCW sort uses atan2 relative to the slice centroid.  This is exact
;   for convex shapes and a good approximation for star-shaped ones.
;   If the slice cuts a highly non-convex boundary (e.g. two separate arcs),
;   the polygon may self-intersect; reduce dz_half to get a thinner, cleaner
;   cross-section, or increase min_cells in plot_shock_boundaries to skip
;   small/irregular groups.
; ------------------------------------------------------------
function shock_slice_boundary, sg_i, z_slice, dz_half, tokpc = tokpc
  compile_opt idl2

  if n_elements(tokpc) eq 0 then tokpc = 1.d

  bx = double(*sg_i.bnd_x)
  by = double(*sg_i.bnd_y)
  bz = double(*sg_i.bnd_z)

  ; --- Select cells within the slice ---
  cut = where(abs(bz - z_slice) le dz_half, n_cut)
  if n_cut lt 3 then return, {n: 0L, x: dblarr(0), y: dblarr(0)}

  sx = bx[cut] * tokpc
  sy = by[cut] * tokpc

  ; --- CCW sort: atan2 relative to the slice centroid ---
  cx = mean(sx)
  cy = mean(sy)
  angle = atan(sy - cy, sx - cx)   ; IDL atan(y,x) = atan2, result in [-pi, pi]
  ord = sort(angle)

  sx = sx[ord]
  sy = sy[ord]

  ; --- Close the polygon (repeat first point) ---
  sx = [sx, sx[0]]
  sy = [sy, sy[0]]

  return, {n: n_cut, x: sx, y: sy}
end


; ------------------------------------------------------------
; plot_shock_boundaries
;
;   Overlay CCW-sorted boundary contours on a 2D map already rendered
;   with cgImage/cgPlot.  Call this *after* setting up the plot axes.
;
; INPUTS
;   sg       - Array of shock group structs (raker_read_shock_group output).
;   z_slice  - Z coordinate of the map plane, in code units.
;   dz_half  - Half-thickness of the slice, in code units.
;
; KEYWORD INPUTS
;   tokpc     - Code units → kpc factor  (default: 1).
;   color     - cgOplot colour string    (default: 'White').
;   thick     - Line thickness           (default: 1.5).
;   linestyle - IDL linestyle integer    (default: 0 = solid).
;   min_cells - Skip groups with fewer shock cells than this (default: 0).
;   n_drawn   - Named variable: set to the number of groups actually drawn.
; ------------------------------------------------------------
pro plot_shock_boundaries, sg, z_slice, dz_half,        $
    tokpc     = tokpc,                                   $
    color     = color,                                   $
    thick     = thick,                                   $
    linestyle = linestyle,                               $
    min_cells = min_cells,                               $
    n_drawn   = n_drawn
  compile_opt idl2

  if n_elements(tokpc)     eq 0 then tokpc     = 1.d
  if n_elements(color)     eq 0 then color     = 'White'
  if n_elements(thick)     eq 0 then thick     = 1.5
  if n_elements(linestyle) eq 0 then linestyle = 0
  if n_elements(min_cells) eq 0 then min_cells = 0L

  n_sg    = n_elements(sg)
  n_drawn = 0L

  for i = 0L, n_sg - 1L do begin
    if sg[i].n_cells lt min_cells then continue

    sl = shock_slice_boundary(sg[i], z_slice, dz_half, tokpc = tokpc)
    if sl.n lt 3 then continue

    cgOplot, sl.x, sl.y, color = color, thick = thick, linestyle = linestyle
    n_drawn++
  endfor

  print, format = '("plot_shock_boundaries: ",I0," / ",I0," groups drawn")', $
    n_drawn, n_sg
end


; ------------------------------------------------------------
; shock_projection_outline
;
;   Projects ALL boundary cells of one shock group onto the XY plane and
;   returns the outermost CCW polygon — no z-slice required.
;
;   Algorithm: polar-bin radial maximum.
;   1. Compute centroid of the projected cloud.
;   2. For each boundary cell, compute polar coords (r, θ) from centroid.
;   3. Divide [0, 2π) into n_bins angular bins.
;   4. In each bin keep only the cell with the largest r  (= outermost point
;      in that direction).
;   5. Connect the survivors in θ order → CCW closed polygon.
;
;   This is exact for convex shapes and gives the true radial envelope for
;   non-convex ones (concavities pointing inward are naturally excluded).
;   Works well even when many cells overlap in XY at different z depths.
;
; INPUTS
;   sg_i   - One element of the sg[] array (raker_read_shock_group output).
;
; KEYWORD INPUTS
;   tokpc  - Code units → kpc factor.  Default: 1.
;   n_bins - Number of angular bins.  Default: 360.
;            Increase for smoother outlines on large groups;
;            decrease if the group has too few boundary cells.
;
; RETURNS
;   Structure { n:long, x:dblarr, y:dblarr }
;     n=0 means fewer than 3 occupied bins were found (skip this group).
;     x,y are in kpc, CCW, polygon-closed (first point appended at end).
; ------------------------------------------------------------
function shock_projection_outline, sg_i, tokpc = tokpc, n_bins = n_bins
  compile_opt idl2

  if n_elements(tokpc)  eq 0 then tokpc  = 1.d
  if n_elements(n_bins) eq 0 then n_bins = 360L

  bx = double(*sg_i.bnd_x) * tokpc
  by = double(*sg_i.bnd_y) * tokpc
  n  = n_elements(bx)
  if n lt 3 then return, {n: 0L, x: dblarr(0), y: dblarr(0)}

  ; --- Centroid of the projected cloud ---
  cx = mean(bx)
  cy = mean(by)

  ; --- Polar coordinates relative to centroid ---
  dx = bx - cx
  dy = by - cy
  r     = sqrt(dx^2 + dy^2)
  theta = atan(dy, dx)                             ; IDL atan(y,x): result in [-π, π]

  ; --- Bin index in [0, n_bins) ---
  theta_norm = (theta + !dpi) mod (2.d * !dpi)     ; remap to [0, 2π)
  bin = long(theta_norm / (2.d * !dpi) * n_bins) < (n_bins - 1L)

  ; --- For each bin, keep the point with maximum r (outermost) ---
  out_x = dblarr(n_bins)
  out_y = dblarr(n_bins)
  r_max = dblarr(n_bins) - 1.d                     ; -1 = empty
  for k = 0L, n - 1L do begin
    b = bin[k]
    if r[k] gt r_max[b] then begin
      r_max[b] = r[k]
      out_x[b] = bx[k]
      out_y[b] = by[k]
    endif
  endfor

  ; --- Collect occupied bins (already in CCW order by construction) ---
  keep = where(r_max ge 0.d, n_keep)
  if n_keep lt 3 then return, {n: 0L, x: dblarr(0), y: dblarr(0)}

  ox = [out_x[keep], out_x[keep[0]]]               ; close polygon
  oy = [out_y[keep], out_y[keep[0]]]

  return, {n: n_keep, x: ox, y: oy}
end


; ------------------------------------------------------------
; plot_shock_projections
;
;   Overlay XY-projection outlines on a 2D map.  No z-slice needed.
;   Call *after* cgImage/cgPlot has set up the axis system.
;
; INPUTS
;   sg  - Array of shock group structs (raker_read_shock_group output).
;
; KEYWORD INPUTS
;   tokpc     - Code units → kpc factor  (default: 1).
;   n_bins    - Angular resolution of the outline  (default: 360).
;   color     - cgOplot colour string    (default: 'White').
;   thick     - Line thickness           (default: 1.5).
;   linestyle - IDL linestyle integer    (default: 0 = solid).
;   min_cells - Skip groups with fewer shock cells than this (default: 0).
;   n_drawn   - Named variable: set to the number of groups actually drawn.
; ------------------------------------------------------------
pro plot_shock_projections, sg,                $
    tokpc     = tokpc,                         $
    n_bins    = n_bins,                        $
    color     = color,                         $
    thick     = thick,                         $
    linestyle = linestyle,                     $
    min_cells = min_cells,                     $
    n_drawn   = n_drawn
  compile_opt idl2

  if n_elements(tokpc)     eq 0 then tokpc     = 1.d
  if n_elements(n_bins)    eq 0 then n_bins    = 360L
  if n_elements(color)     eq 0 then color     = 'White'
  if n_elements(thick)     eq 0 then thick     = 1.5
  if n_elements(linestyle) eq 0 then linestyle = 0
  if n_elements(min_cells) eq 0 then min_cells = 0L

  n_sg    = n_elements(sg)
  n_drawn = 0L

  for i = 0L, n_sg - 1L do begin
    if sg[i].n_cells lt min_cells then continue

    ol = shock_projection_outline(sg[i], tokpc = tokpc, n_bins = n_bins)
    if ol.n lt 3 then continue

    cgOplot, ol.x, ol.y, color = color, thick = thick, linestyle = linestyle
    n_drawn++
  endfor

  print, format = '("plot_shock_projections: ",I0," / ",I0," groups drawn")', $
    n_drawn, n_sg
end
