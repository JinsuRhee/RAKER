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
  mach = DBLARR(n_cell)
  divv  = DBLARR(n_cell)
  for i = 1l, 22l do begin
    cut = where(shock.lv eq i, ncut)
    if ncut eq 0l then continue
    i1 = i0 + ncut - 1l

    cell.levelind[i, 0] = i0
    cell.levelind[i, 1] = i1
    cell.levelind[i, 2] = ncut

    shock2[i0 : i1] = shock[cut]
    mach[i0:i1]  = shock[cut].mach
    divv[i0:i1] = shock[cut].divv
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

  cell.dum1 = PTR_NEW(mach)
  cell.dum2 = PTR_NEW(divv)
  return, cell
end

pro nc
  compile_opt idl2

  v = obj_new('veluga', '~/NC_Preprocessing/vrheader_NC.txt', num_thread = 20l)

  n_snap = 620l
  restore, '/data100/jinsu/NC_gas/var/all/h_' + string(n_snap, format = '(I4.4)') + '.sav'

  ; ;
  ;shock = raker_read_shock('/data100/jinsu/RAKER/shock.dat')
  
tic
  ;shock_cell = make_shocktocell(v, n_snap, shock)
toc, /verbose
  ; ;
  h0 = h[0]
  h1 = h[39997l]

  info = v.g_info(n_snap)

  cen = ([h0.xc, h0.yc, h0.zc] + [h1.xc, h1.yc, h1.zc]) / 2.d
  dd = v.g_d3D(h0.xc, h0.yc, h0.zc, [h1.xc, h1.yc, h1.zc])

  ;cell = v.g_cell(n_snap, h0.xc, h0.yc, h0.zc, dd)

  tokpc = info.unit_l / info.cgs.kpc

  ; shock_cell.xx is in kpc; cell.xx from g_cell is also in kpc — compare directly

  ;d = v.g_d3D(*shock_cell.xx, *shock_cell.yy, *shock_cell.zz, [shock[0].x, shock[0].y, shock[0].z] * tokpc)
  ;cut = where(d eq min(d))

  ;stop
  ; gasmap = v.d_box2Map(n_snap, cen[0], cen[1], cen[2], dd / 2.d, /d_cell, cell_type = ['T'], $
  ; cell_weight = ['MW'], fig_dz = 100.)
  restore, '~/scratch/tmp2.sav'
  ; ;-----
  ;shock_cell.temp = ptr_new( (*shock_cell.dum1) > 0.d)
  ; smap_ind = v.g_boundind(xx = *shock_cell.xx, yy = *shock_cell.yy, zz = *shock_cell.zz, $
  ; xr = [-1.d, 1.d] * dd / 2.d + cen[0], yr = [-1.d, 1.d] * dd / 2.d + cen[1], zr = [-1.d, 1.d] * 100.d + cen[2])
  ; ctmp = v.g_extract(shock_cell, smap_ind.ind)
  ;shockmap = v.d_cell(n_snap, shock_cell, cen = cen, dx = [dd / 2.d, dd / 2.d, 100.], n_pix = 1000l, amrtype = ['MAX'], amrvar = ['T'], /memeff, info = info)

  ;shock_cell.temp = ptr_new( (*shock_cell.dum2) )
  ;divvmap = v.d_cell(n_snap, shock_cell, cen = cen, dx = [dd / 2.d, dd / 2.d, 100.], n_pix = 1000l, amrtype = ['MW'], amrvar = ['T'], /memeff, info = info)
  ;save, filename='~/scratch/tmp2.sav', gasmap, shockmap, divvmap

  iname = '~/RAKER/example/nc.eps'

  cgPS_open, iname, /encapsulated
  cgdisplay, 1200, 600
  gasimg = v.d_minmax(gasmap.den, 1e6, 1e8, stype = 'log2')
  shockimg = v.d_minmax(shockmap.map, 2, 5, stype = 'lin')
  divvimg	= v->d_minmax(divvmap.map, -1e1, 1e1, stype='lin')
  loadct, 56
  cgImage, byte(gasimg * 255.d), /noerase, position = [0., 0., 0.5, 1.]

  loadct, 73
  cgImage, byte(divvimg * 255.d), /noerase, position = [0.5, 0., 1., 1.]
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
