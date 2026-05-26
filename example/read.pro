; ============================================================
; read.pro  —  RAKER output reader
;
;   raker_read_shock(file)        → array[n_cells] of cell structs
;   raker_read_shock_group(file)  → array[n_groups] of group structs
;   raker_example, dir            → quick summary print
;
; Files are written in native (little-endian on x86 Linux) byte order.
; If reading on a big-endian machine, open with /SWAP_ENDIAN.
; ============================================================


; ------------------------------------------------------------
; raker_read_shock
;   Reads shock.dat (version 3).
;   Returns an array of structures, one per cell (ALL cells),
;   sorted by group_id: non-shock cells (gid=-1) first, then
;   shock cells in group_id order.
;
;   Fields per cell:
;     x, y, z, rho, p, T, divV, S  : DOUBLE
;     Mach                          : FLOAT   (0 for non-shock)
;     lv, gid                       : LONG    (gid=-1 for non-shock)
;     is_shock                      : LONG    (1=shock, 0=not shock)
; ------------------------------------------------------------
FUNCTION raker_read_shock, filename

  OPENR, lun, filename, /GET_LUN

  ; ── Header ──────────────────────────────────────────────
  magic     = BYTARR(4)
  version   = 0L
  n_cells   = 0LL
  rec_bytes = 0L
  READU, lun, magic
  READU, lun, version
  READU, lun, n_cells
  READU, lun, rec_bytes

  PRINT, FORMAT='("shock.dat  magic=",A,"  version=",I0,"  n_cells=",I0,"  rec_bytes=",I0)', $
         STRING(magic), version, n_cells, rec_bytes

  IF STRING(magic) NE 'RKSC' THEN $
    MESSAGE, 'Bad magic: expected RKSC, got ' + STRING(magic)

  ; ── Records ─────────────────────────────────────────────
  ; Layout (80 bytes): 8×double + float + 3×long
  ; is_shock replaces the former pad field (version 3+)
  template = { x:0D, y:0D, z:0D, rho:0D, p:0D, T:0D, divV:0D, S:0D, $
               Mach:0.0, lv:0L, gid:0L, is_shock:0L }
  data = REPLICATE(template, n_cells)
  READU, lun, data

  FREE_LUN, lun
  RETURN, data
END


; ------------------------------------------------------------
; raker_read_shock_group
;   Reads shock_group.dat (version 1).
;   Returns an array of structures, one per group, sorted by
;   mach_peak descending (highest Mach first) as written.
;
;   Fixed fields per group:
;     gid, n_cells, n_boundary : LONG
;     mach_peak, mach_mean     : DOUBLE
;     cx, cy, cz               : DOUBLE  (centroid)
;     area                     : DOUBLE  (sum of dx^2, shock surface area)
;     xmin,xmax,ymin,ymax,zmin,zmax : DOUBLE  (bounding box)
;
;   Variable boundary cells (heap pointers, dereference with *):
;     bnd_x, bnd_y, bnd_z  : PTR → FLTARR(n_boundary)
;
;   Call HEAP_FREE, groups  when done to release boundary cell memory.
; ------------------------------------------------------------
FUNCTION raker_read_shock_group, filename

  OPENR, lun, filename, /GET_LUN

  ; ── Header ──────────────────────────────────────────────
  magic    = BYTARR(4)
  version  = 0L
  n_groups = 0L
  READU, lun, magic
  READU, lun, version
  READU, lun, n_groups

  PRINT, FORMAT='("shock_group.dat  magic=",A,"  version=",I0,"  n_groups=",I0)', $
         STRING(magic), version, n_groups

  IF STRING(magic) NE 'RKSG' THEN $
    MESSAGE, 'Bad magic: expected RKSG, got ' + STRING(magic)

  ; ── Allocate result array ────────────────────────────────
  template = { gid:0L, n_cells:0L, n_boundary:0L, $
               mach_peak:0D, mach_mean:0D, $
               cx:0D, cy:0D, cz:0D, area:0D, $
               xmin:0D, xmax:0D, ymin:0D, ymax:0D, zmin:0D, zmax:0D, $
               bnd_x:PTR_NEW(), bnd_y:PTR_NEW(), bnd_z:PTR_NEW() }
  groups = REPLICATE(template, n_groups)

  ; ── Read each group ──────────────────────────────────────
  FOR i = 0L, n_groups - 1L DO BEGIN

    ; Fixed header: 4×int32 (16 bytes) + 12×double (96 bytes) = 112 bytes
    gid32     = 0L  &  nc  = 0L  &  nb  = 0L  &  pad = 0L
    mach_peak = 0D  &  mach_mean = 0D
    cx = 0D  &  cy = 0D  &  cz = 0D  &  area = 0D
    xmin = 0D  &  xmax = 0D
    ymin = 0D  &  ymax = 0D
    zmin = 0D  &  zmax = 0D

    READU, lun, gid32, nc, nb, pad
    READU, lun, mach_peak, mach_mean, cx, cy, cz, area
    READU, lun, xmin, xmax, ymin, ymax, zmin, zmax

    groups[i].gid        = gid32
    groups[i].n_cells    = nc
    groups[i].n_boundary = nb
    groups[i].mach_peak  = mach_peak
    groups[i].mach_mean  = mach_mean
    groups[i].cx         = cx
    groups[i].cy         = cy
    groups[i].cz         = cz
    groups[i].area       = area
    groups[i].xmin       = xmin  &  groups[i].xmax = xmax
    groups[i].ymin       = ymin  &  groups[i].ymax = ymax
    groups[i].zmin       = zmin  &  groups[i].zmax = zmax

    ; Variable part: nb × {x,y,z} floats  (12 bytes each)
    ; bxyz[0,k]=x  bxyz[1,k]=y  bxyz[2,k]=z  for k=0..nb-1
    IF nb GT 0 THEN BEGIN
      bxyz = FLTARR(3, nb)
      READU, lun, bxyz
      groups[i].bnd_x = PTR_NEW(REFORM(bxyz[0,*]))
      groups[i].bnd_y = PTR_NEW(REFORM(bxyz[1,*]))
      groups[i].bnd_z = PTR_NEW(REFORM(bxyz[2,*]))
    ENDIF ELSE BEGIN
      groups[i].bnd_x = PTR_NEW(FLTARR(0))
      groups[i].bnd_y = PTR_NEW(FLTARR(0))
      groups[i].bnd_z = PTR_NEW(FLTARR(0))
    ENDELSE

  ENDFOR

  FREE_LUN, lun
  RETURN, groups
END


; ------------------------------------------------------------
; raker_example
;   Quick sanity-check print.  Call as:
;     raker_example, '/path/to/output/dir'
; ------------------------------------------------------------
PRO raker_example, dir

  IF N_ELEMENTS(dir) EQ 0 THEN dir = '.'

  ; ── shock cells ─────────────────────────────────────────
  sc = raker_read_shock(dir + '/shock.dat')
  n     = N_ELEMENTS(sc)
  w     = WHERE(sc.is_shock EQ 1, nshock)
  PRINT, FORMAT='("  ",I0," total cells  (",I0," shock)")', n, nshock
  IF nshock GT 0 THEN BEGIN
    PRINT, FORMAT='("  Mach  : ",F6.2," – ",F6.2)', MIN(sc[w].Mach), MAX(sc[w].Mach)
    PRINT, FORMAT='("  groups: ",I0," – ",I0)',      MIN(sc[w].gid),  MAX(sc[w].gid)
  ENDIF

  ; ── shock groups ─────────────────────────────────────────
  sg = raker_read_shock_group(dir + '/shock_group.dat')
  ng = N_ELEMENTS(sg)
  PRINT, FORMAT='("  ",I0," shock groups loaded")', ng

  ntop = (ng LT 5) ? ng : 5
  PRINT, '  Top groups by Mach peak:'
  FOR i = 0, ntop - 1 DO $
    PRINT, FORMAT='("    gid=",I6,"  Mach_peak=",F6.2,"  n_cells=",I0,"  n_bnd=",I0)', $
           sg[i].gid, sg[i].mach_peak, sg[i].n_cells, sg[i].n_boundary

  ; ── example: boundary cell coords of the strongest group ─
  IF ng GT 0 AND sg[0].n_boundary GT 0 THEN BEGIN
    bx = *sg[0].bnd_x
    by = *sg[0].bnd_y
    bz = *sg[0].bnd_z
    PRINT, FORMAT='("  Group 0 boundary: ",I0," cells  x=[",F8.4,",",F8.4,"]")', $
           N_ELEMENTS(bx), MIN(bx), MAX(bx)
  ENDIF

  ; Release heap memory
  HEAP_FREE, sg

END
