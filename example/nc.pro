; ============================================================
; shock_boundary_plot.pro
;
; --- Z-slice method (cross-section at one z-plane) ---
; shock_slice_boundary(sg_i, z_slice, dz_half, tokpc=tokpc)
; → {n, x, y}  CCW-sorted closed polygon in kpc
;
; plot_shock_boundaries, sg, z_slice, dz_half, ...
; → draws all group boundaries as polygon overlays
;
; --- XY projection method (true outermost silhouette) ---
; shock_projection_outline(sg_i, tokpc=tokpc, n_bins=n_bins)
; → {n, x, y}  outermost CCW polygon of the full XY projection
;
; plot_shock_projections, sg, ...
; → draws all projection outlines
;
; Units
; z_slice, dz_half  : code units  (bnd_z values are [0..1] box coords)
; returned x,y      : kpc  (code units × tokpc)
;
; ============================================================

; ------------------------------------------------------------
; shock_slice_boundary
;
; Slices the 3D boundary cell cloud of one shock group at z=z_slice,
; sorts the 2D section counter-clockwise, and returns a closed polygon.
;
; INPUTS
; sg_i    - One element of the sg[] array (raker_read_shock_group output).
; z_slice - Z coordinate of the map plane, in code units.
; dz_half - Half-thickness of the slice (code units).
; Typical: half the map integration depth expressed in code units.
; e.g.  dz_half = 50.d / tokpc   for a 100 kpc deep slice.
;
; KEYWORD INPUTS
; tokpc   - Conversion factor: kpc per code unit  (info.unit_l / info.cgs.kpc).
; Default: 1 (coordinates returned as-is).
;
; RETURNS
; Structure { n:long, x:dblarr, y:dblarr }
; n   : number of boundary cells found in slice (0 means nothing to draw)
; x,y : CCW-sorted, polygon-closed coordinates in kpc
; (first point repeated at end — pass directly to cgOplot)
;
; NOTES
; The CCW sort uses atan2 relative to the slice centroid.  This is exact
; for convex shapes and a good approximation for star-shaped ones.
; If the slice cuts a highly non-convex boundary (e.g. two separate arcs),
; the polygon may self-intersect; reduce dz_half to get a thinner, cleaner
; cross-section, or increase min_cells in plot_shock_boundaries to skip
; small/irregular groups.
; ------------------------------------------------------------
function shock_slice_boundary, sg_i, z_slice, dz_half, tokpc = tokpc
  compile_opt idl2

  if n_elements(tokpc) eq 0 then tokpc = 1.d

  bx = double(*sg_i.bnd_x)
  by = double(*sg_i.bnd_y)
  bz = double(*sg_i.bnd_z)

  ; --- Select cells within the slice ---
  cut = where(abs(bz - z_slice) le dz_half, n_cut)
  if n_cut lt 3 then return, {n: 0l, x: dblarr(0), y: dblarr(0)}

  sx = bx[cut] * tokpc
  sy = by[cut] * tokpc

  ; --- CCW sort: atan2 relative to the slice centroid ---
  cx = mean(sx)
  cy = mean(sy)
  angle = atan(sy - cy, sx - cx) ; IDL atan(y,x) = atan2, result in [-pi, pi]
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
; Overlay CCW-sorted boundary contours on a 2D map already rendered
; with cgImage/cgPlot.  Call this *after* setting up the plot axes.
;
; INPUTS
; sg       - Array of shock group structs (raker_read_shock_group output).
; z_slice  - Z coordinate of the map plane, in code units.
; dz_half  - Half-thickness of the slice, in code units.
;
; KEYWORD INPUTS
; tokpc     - Code units → kpc factor  (default: 1).
; color     - cgOplot colour string    (default: 'White').
; thick     - Line thickness           (default: 1.5).
; linestyle - IDL linestyle integer    (default: 0 = solid).
; min_cells - Skip groups with fewer shock cells than this (default: 0).
; n_drawn   - Named variable: set to the number of groups actually drawn.
; ------------------------------------------------------------
pro plot_shock_boundaries, sg, z_slice, dz_half, $
  tokpc = tokpc, $
  color = color, $
  thick = thick, $
  linestyle = linestyle, $
  min_cells = min_cells, $
  n_drawn = n_drawn
  compile_opt idl2

  if n_elements(tokpc) eq 0 then tokpc = 1.d
  if n_elements(color) eq 0 then color = 'White'
  if n_elements(thick) eq 0 then thick = 1.5
  if n_elements(linestyle) eq 0 then linestyle = 0
  if n_elements(min_cells) eq 0 then min_cells = 0l

  n_sg = n_elements(sg)
  n_drawn = 0l

  for i = 0l, n_sg - 1l do begin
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
; Projects ALL boundary cells of one shock group onto the XY plane and
; returns the outermost CCW polygon — no z-slice required.
;
; Algorithm: polar-bin radial maximum.
; 1. Compute centroid of the projected cloud.
; 2. For each boundary cell, compute polar coords (r, θ) from centroid.
; 3. Divide [0, 2π) into n_bins angular bins.
; 4. In each bin keep only the cell with the largest r  (= outermost point
; in that direction).
; 5. Connect the survivors in θ order → CCW closed polygon.
;
; This is exact for convex shapes and gives the true radial envelope for
; non-convex ones (concavities pointing inward are naturally excluded).
; Works well even when many cells overlap in XY at different z depths.
;
; INPUTS
; sg_i   - One element of the sg[] array (raker_read_shock_group output).
;
; KEYWORD INPUTS
; tokpc  - Code units → kpc factor.  Default: 1.
; n_bins - Number of angular bins.  Default: 360.
; Increase for smoother outlines on large groups;
; decrease if the group has too few boundary cells.
;
; RETURNS
; Structure { n:long, x:dblarr, y:dblarr }
; n=0 means fewer than 3 occupied bins were found (skip this group).
; x,y are in kpc, CCW, polygon-closed (first point appended at end).
; ------------------------------------------------------------
function shock_projection_outline, sg_i, tokpc = tokpc, n_bins = n_bins
  compile_opt idl2

  if n_elements(tokpc) eq 0 then tokpc = 1.d
  if n_elements(n_bins) eq 0 then n_bins = 360l

  bx = double(*sg_i.bnd_x) * tokpc
  by = double(*sg_i.bnd_y) * tokpc
  n = n_elements(bx)
  if n lt 3 then return, {n: 0l, x: dblarr(0), y: dblarr(0)}

  ; --- Centroid of the projected cloud ---
  cx = mean(bx)
  cy = mean(by)

  ; --- Polar coordinates relative to centroid ---
  dx = bx - cx
  dy = by - cy
  r = sqrt(dx ^ 2 + dy ^ 2)
  theta = atan(dy, dx) ; IDL atan(y,x): result in [-π, π]

  ; --- Bin index in [0, n_bins) ---
  theta_norm = (theta + !dpi) mod (2.d * !dpi) ; remap to [0, 2π)
  bin = long(theta_norm / (2.d * !dpi) * n_bins) < (n_bins - 1l)

  ; --- For each bin, keep the point with maximum r (outermost) ---
  out_x = dblarr(n_bins)
  out_y = dblarr(n_bins)
  r_max = dblarr(n_bins) - 1.d ; -1 = empty
  for k = 0l, n - 1l do begin
    b = bin[k]
    if r[k] gt r_max[b] then begin
      r_max[b] = r[k]
      out_x[b] = bx[k]
      out_y[b] = by[k]
    endif
  endfor

  ; --- Collect occupied bins (already in CCW order by construction) ---
  keep = where(r_max ge 0.d, n_keep)
  if n_keep lt 3 then return, {n: 0l, x: dblarr(0), y: dblarr(0)}

  ox = [out_x[keep], out_x[keep[0]]] ; close polygon
  oy = [out_y[keep], out_y[keep[0]]]

  return, {n: n_keep, x: ox, y: oy}
end

; ------------------------------------------------------------
; plot_shock_projections
;
; Overlay XY-projection outlines on a 2D map.  No z-slice needed.
; Call *after* cgImage/cgPlot has set up the axis system.
;
; INPUTS
; sg  - Array of shock group structs (raker_read_shock_group output).
;
; KEYWORD INPUTS
; tokpc     - Code units → kpc factor  (default: 1).
; n_bins    - Angular resolution of the outline  (default: 360).
; color     - cgOplot colour string    (default: 'White').
; thick     - Line thickness           (default: 1.5).
; linestyle - IDL linestyle integer    (default: 0 = solid).
; min_cells - Skip groups with fewer shock cells than this (default: 0).
; n_drawn   - Named variable: set to the number of groups actually drawn.
; ------------------------------------------------------------
pro plot_shock_projections, sg, $
  tokpc = tokpc, $
  n_bins = n_bins, $
  color = color, $
  thick = thick, $
  linestyle = linestyle, $
  min_cells = min_cells, $
  n_drawn = n_drawn
  compile_opt idl2

  if n_elements(tokpc) eq 0 then tokpc = 1.d
  if n_elements(n_bins) eq 0 then n_bins = 360l
  if n_elements(color) eq 0 then color = 'White'
  if n_elements(thick) eq 0 then thick = 1.5
  if n_elements(linestyle) eq 0 then linestyle = 0
  if n_elements(min_cells) eq 0 then min_cells = 0l

  n_sg = n_elements(sg)
  n_drawn = 0l

  for i = 0l, n_sg - 1l do begin
    if sg[i].n_cells lt min_cells then continue

    ol = shock_projection_outline(sg[i], tokpc = tokpc, n_bins = n_bins)
    if ol.n lt 3 then continue

    cgOplot, ol.x, ol.y, color = color, thick = thick, linestyle = linestyle
    ; cgOplot, ol.x, ol.y, psym = 16, symsize = 3.0
    n_drawn++
  endfor

  print, format = '("plot_shock_projections: ",I0," / ",I0," groups drawn")', $
    n_drawn, n_sg
end

function raker_read_shock_group, filename
  compile_opt idl2

  openr, lun, filename, /get_lun

  ; ── Header ──────────────────────────────────────────────
  magic = bytarr(4)
  version = 0l
  n_groups = 0l
  readu, lun, magic
  readu, lun, version
  readu, lun, n_groups

  print, format = '("shock_group.dat  magic=",A,"  version=",I0,"  n_groups=",I0)', $
    string(magic), version, n_groups

  if string(magic) ne 'RKSG' then $
    message, 'Bad magic: expected RKSG, got ' + string(magic)

  ; ── Allocate result array ────────────────────────────────
  template = {gid: 0l, n_cells: 0l, n_boundary: 0l, $
    mach_peak: 0d, mach_mean: 0d, $
    cx: 0d, cy: 0d, cz: 0d, area: 0d, $
    xmin: 0d, xmax: 0d, ymin: 0d, ymax: 0d, zmin: 0d, zmax: 0d, $
    bnd_x: ptr_new(), bnd_y: ptr_new(), bnd_z: ptr_new()}
  groups = replicate(template, n_groups)

  ; ── Read each group ──────────────────────────────────────
  for i = 0l, n_groups - 1l do begin
    ; Fixed header: 4×int32 (16 bytes) + 12×double (96 bytes) = 112 bytes
    gid32 = 0l
    nc = 0l
    nb = 0l
    pad = 0l
    mach_peak = 0d
    mach_mean = 0d
    cx = 0d
    cy = 0d
    cz = 0d
    area = 0d
    xmin = 0d
    xmax = 0d
    ymin = 0d
    ymax = 0d
    zmin = 0d
    zmax = 0d

    readu, lun, gid32, nc, nb, pad
    readu, lun, mach_peak, mach_mean, cx, cy, cz, area
    readu, lun, xmin, xmax, ymin, ymax, zmin, zmax

    groups[i].gid = gid32
    groups[i].n_cells = nc
    groups[i].n_boundary = nb
    groups[i].mach_peak = mach_peak
    groups[i].mach_mean = mach_mean
    groups[i].cx = cx
    groups[i].cy = cy
    groups[i].cz = cz
    groups[i].area = area
    groups[i].xmin = xmin
    groups[i].xmax = xmax
    groups[i].ymin = ymin
    groups[i].ymax = ymax
    groups[i].zmin = zmin
    groups[i].zmax = zmax

    ; Variable part: nb × {x,y,z} floats  (12 bytes each)
    ; bxyz[0,k]=x  bxyz[1,k]=y  bxyz[2,k]=z  for k=0..nb-1
    if nb gt 0 then begin
      bxyz = fltarr(3, nb)
      readu, lun, bxyz
      groups[i].bnd_x = ptr_new(reform(bxyz[0, *]))
      groups[i].bnd_y = ptr_new(reform(bxyz[1, *]))
      groups[i].bnd_z = ptr_new(reform(bxyz[2, *]))
    endif else begin
      groups[i].bnd_x = ptr_new(fltarr(0))
      groups[i].bnd_y = ptr_new(fltarr(0))
      groups[i].bnd_z = ptr_new(fltarr(0))
    endelse
  endfor

  free_lun, lun
  RETURN, groups
end

function raker_read_shock, filename
  compile_opt idl2

  openr, lun, filename, /get_lun

  ; ── Header ──────────────────────────────────────────────
  magic = bytarr(4)
  version = 0l
  n_cells = 0ll
  rec_bytes = 0l
  readu, lun, magic
  readu, lun, version
  readu, lun, n_cells
  readu, lun, rec_bytes

  print, format = '("shock.dat  magic=",A,"  version=",I0,"  n_cells=",I0,"  rec_bytes=",I0)', $
    string(magic), version, n_cells, rec_bytes

  if string(magic) ne 'RKSC' then $
    message, 'Bad magic: expected RKSC, got ' + string(magic)

  ; ── Records ─────────────────────────────────────────────
  ; Layout (80 bytes): 8×double + float + 3×long
  ; is_shock=1 if shock cell, 0 otherwise (version 3+)
  template = {x: 0d, y: 0d, z: 0d, rho: 0d, p: 0d, t: 0d, divV: 0d, s: 0d, $
    mach: 0.0, lv: 0l, gid: 0l, is_shock: 0l}
  data = replicate(template, n_cells)
  readu, lun, data

  free_lun, lun
  return, data
end

function make_shocktocell, v, snap, shock
  compile_opt idl2

  n_cell = n_elements(shock)
  cell = v.allocate(n_cell, type = 'cell', /memeff)

  info = v.g_info(snap)

  shock2 = shock
  i0 = 0l
  mach = dblarr(n_cell)
  divv = dblarr(n_cell)
  for i = 1l, 22l do begin
    cut = where(shock.lv eq i, ncut)
    if ncut eq 0l then continue
    i1 = i0 + ncut - 1l

    cell.levelind[i, 0] = i0
    cell.levelind[i, 1] = i1
    cell.levelind[i, 2] = ncut

    shock2[i0 : i1] = shock[cut]
    mach[i0 : i1] = shock[cut].mach
    divv[i0 : i1] = shock[cut].divv
    i0 = i1 + 1l
  endfor

  shock = shock2

  cell.xx = ptr_new(shock.x * info.unit_l / info.cgs.kpc)
  cell.yy = ptr_new(shock.y * info.unit_l / info.cgs.kpc)
  cell.zz = ptr_new(shock.z * info.unit_l / info.cgs.kpc)
  cell.den = ptr_new(shock.rho * info.unit_nh)
  cell.temp = ptr_new(shock.t * info.unit_t2)

  dx = 1.d / 2.d ^ (shock.lv * 1.d) ; * info.unit_l / info.cgs.kpc
  cell.dx = ptr_new(dx * info.unit_l / info.cgs.kpc)

  cell.level = ptr_new(shock.lv)
  mp = dx ^ 3.d * info.unit_d * info.unit_l ^ 3.d / info.cgs.m_sun
  cell.mp = ptr_new(mp)

  cell.dum1 = ptr_new(mach)
  cell.dum2 = ptr_new(divv)
  return, cell
end

function get_shockmap, v, n_snap, shock, cen, rr
  compile_opt idl2
  info = v.g_info(n_snap)
  tag = 0

  for i = 14l, 22l do begin
    cut = where(shock.lv eq i, ncut)
    if ncut eq 0l then continue

    shock_cell = make_shocktocell(v, n_snap, shock[cut])

    i0 = shock_cell.levelind[i, 0]
    i1 = shock_cell.levelind[i, 1]

    tmp = v.g_extract(shock_cell, lindgen(i1 - i0 + 1) + i0)

    tmp.temp = ptr_new((*tmp.dum1) > 0.d)
    ts_mw = v.d_cell(n_snap, tmp, cen = cen, dx = [rr, rr, rr], n_pix = 1000l, amrtype = ['MW'], amrvar = ['T'], /memeff, info = info)
    ts_max = v.d_cell(n_snap, tmp, cen = cen, dx = [rr, rr, rr], n_pix = 1000l, amrtype = ['MAX'], amrvar = ['T'], /memeff, info = info)

    tmp.temp = ptr_new(*tmp.dum2)
    tv_mw = v.d_cell(n_snap, tmp, cen = cen, dx = [rr, rr, rr], n_pix = 1000l, amrtype = ['MW'], amrvar = ['T'], /memeff, info = info)

    if tag eq 0l then begin
      shockmap_mw = ts_mw
      shockmap_max = ts_max
      divvmap_mw = tv_mw
    endif else begin
      shockmap_mw.map += ts_mw.map
      shockmap_mw.map0 += ts_mw.map0

      shockmap_max.map = (shockmap_max.map > ts_max.map)

      divvmap_mw.map += tv_mw.map
      divvmap_mw.map0 += tv_mw.map0
    endelse

    tag++
  endfor

  cut = where(shockmap_mw.map0 gt 0.)
  shockmap_mw.map[cut] /= shockmap_mw.map0[cut]

  cut = where(divvmap_mw.map0 gt 0.)
  divvmap_mw.map[cut] /= divvmap_mw.map0[cut]

  return, {shock_mw: shockmap_mw, shock_max: shockmap_max, divvmap_mw: divvmap_mw}
end

pro nc
  compile_opt idl2

  v = obj_new('veluga', '~/NC_Preprocessing/vrheader_NC.txt', num_thread = 20l)

  n_snap = 851l

  info = v.g_info(851l)
  tokpc = info.unit_l / info.cgs.kpc
  cen = [0.515d, 0.495d, 0.5d] * tokpc
  rr = 0.02d * tokpc

  ; ;-----
  ; gasmap = v.d_box2Map(n_snap, cen[0], cen[1], cen[2], rr, /d_cell, cell_type = ['T', 'T'], cell_weight = ['MW', 'MAX'])
  ; save, filename = '/data100/jinsu/RAKER/tmp.sav', gasmap
  restore, '/data100/jinsu/RAKER/tmp.sav'

  shock = raker_read_shock('/data100/jinsu/RAKER/shock_00851.dat')
  map = get_shockmap(v, n_snap, shock, cen, rr)
  save, filename = '/data100/jinsu/RAKER/tmp2.sav', map

  restore, '/data100/jinsu/RAKER/tmp2.sav'

  ; ;-----
  iname = '~/RAKER/example/nc2.eps'
  cgPS_open, iname, /encapsulated
  cgDisplay, 1200, 400

  gasimg = v.d_minmax(gasmap[1].den, 3e7, 5e8, stype = 'log2')

  loadct, 7
  cgImage, byte(gasimg * 255.d), /noerase, position = [0., 0., 1. / 3, 1.]

  shockimg = v.d_minmax(map.shock_max.map, 2., 10., stype = 'lin')
  loadct, 53
  cgImage, byte(shockimg * 255.d), /noerase, position = [1. / 3, 0., 2. / 3, 1.]

  divvimg = v.d_minmax(map.divvmap_mw.map, -1e1, 1e1, stype = 'lin')
  loadct, 73
  cgimage, byte(divvimg * 255.d), /noerase, position = [2. / 3, 0., 1., 1.]

  cgPS_close
  js_makepng, epsname = iname
  stop
  ; restore, '/data100/jinsu/NC_gas/var/all/h_' + string(n_snap, format = '(I4.4)') + '.sav'

  ; ;
  ; shock = raker_read_shock('/data100/jinsu/RAKER/shock.dat')
  sg = raker_read_shock_group('/data100/jinsu/RAKER/shock_group_00620.dat')
  cut = where(sg.n_cells gt 100.)
  sg = sg[cut]

  tic
  ; shock_cell = make_shocktocell(v, n_snap, shock)
  toc, /verbose
  ; ;
  h0 = h[0]
  h1 = h[39997l]

  info = v.g_info(n_snap)

  cen = ([h0.xc, h0.yc, h0.zc] + [h1.xc, h1.yc, h1.zc]) / 2.d
  dd = v.g_d3D(h0.xc, h0.yc, h0.zc, [h1.xc, h1.yc, h1.zc])

  xr = [-1., 1.] * dd / 2. + cen[0]
  yr = [-1., 1.] * dd / 2. + cen[1]
  zr = [-1., 1.] * 100.d + cen[2]
  ; cell = v.g_cell(n_snap, h0.xc, h0.yc, h0.zc, dd)

  tokpc = info.unit_l / info.cgs.kpc

  ; shock_cell.xx is in kpc; cell.xx from g_cell is also in kpc — compare directly

  ; d = v.g_d3D(*shock_cell.xx, *shock_cell.yy, *shock_cell.zz, [shock[0].x, shock[0].y, shock[0].z] * tokpc)
  ; cut = where(d eq min(d))

  ; stop
  ; gasmap = v.d_box2Map(n_snap, cen[0], cen[1], cen[2], dd / 2.d, /d_cell, cell_type = ['T'], $
  ; cell_weight = ['MW'], fig_dz = 100.)
  restore, '~/scratch/tmp2.sav'
  ; ;-----
  ; shock_cell.temp = ptr_new( (*shock_cell.dum1) > 0.d)
  ; smap_ind = v.g_boundind(xx = *shock_cell.xx, yy = *shock_cell.yy, zz = *shock_cell.zz, $
  ; xr = [-1.d, 1.d] * dd / 2.d + cen[0], yr = [-1.d, 1.d] * dd / 2.d + cen[1], zr = [-1.d, 1.d] * 100.d + cen[2])
  ; ctmp = v.g_extract(shock_cell, smap_ind.ind)
  ; shockmap = v.d_cell(n_snap, shock_cell, cen = cen, dx = [dd / 2.d, dd / 2.d, 100.], n_pix = 1000l, amrtype = ['MAX'], amrvar = ['T'], /memeff, info = info)

  ; shock_cell.temp = ptr_new( (*shock_cell.dum2) )
  ; divvmap = v.d_cell(n_snap, shock_cell, cen = cen, dx = [dd / 2.d, dd / 2.d, 100.], n_pix = 1000l, amrtype = ['MW'], amrvar = ['T'], /memeff, info = info)
  ; save, filename='~/scratch/tmp2.sav', gasmap, shockmap, divvmap

  iname = '~/RAKER/example/nc.eps'

  cgPS_open, iname, /encapsulated
  cgdisplay, 1200, 600
  gasimg = v.d_minmax(gasmap.den, 1e6, 1e8, stype = 'log2')
  shockimg = v.d_minmax(shockmap.map, 2, 5, stype = 'lin')
  divvimg = v.d_minmax(divvmap.map, -1e1, 1e1, stype = 'lin')
  loadct, 56
  cgImage, byte(gasimg * 255.d), /noerase, position = [0., 0., 0.5, 1.]

  loadct, 73
  cgImage, byte(divvimg * 255.d), /noerase, position = [0., 0., 0.5, 1.]
  loadct, 73
  cgImage, byte(divvimg * 255.d), /noerase, position = [0.5, 0., 1., 1.]

  cgplot, 0, 0, /nodata, /noerase, xr = [xr[0], xr[1]], yr = [yr[0], yr[1]], $
    position = [0.5, 0., 1., 1.], xstyle = 4, ystyle = 4

  ; Map z-centre and slice half-thickness in code units.
  ; dz_half = 50 kpc / tokpc  corresponds to a 100 kpc deep projection.

  ; --- Option A: Z-slice cross-section ---
  ; plot_shock_boundaries, sg, z_slice, dz_half, $
  ; tokpc = tokpc, $
  ; color = 'White', $
  ; thick = 1.5, $
  ; min_cells = 1000l, $
  ; n_drawn = n_drawn
  ; print, 'groups with boundary drawn: ', n_drawn
  cut = where(sg.cz * tokpc gt zr[0] and sg.cz * tokpc lt zr[1])
  sg = sg[cut]

  ; --- Option B: Full XY projection — outermost silhouette, no slice ---
  plot_shock_projections, sg, $
    tokpc = tokpc, color = 'Cyan', thick = 1.5, min_cells = 500l, $
    n_drawn = 90, linestyle = 0
  cgPS_Close
  js_makepng, epsname = iname
  stop

  d3d = v.g_d3D(h.xc, h.yc, h.zc, [h[0].xc, h[0].yc, h[0].zc])

  cut = where(d3d lt 2.d * h[0].r_200Crit and d3d gt 0.)
  h_in = h[cut]

  sortind = reverse(sort(h_in.mass_200Crit))

  h_in = h_in[sortind]

  stop
end
