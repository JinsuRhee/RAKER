module AMR_Tree
  implicit none
  integer, parameter, public :: i4b = selected_int_kind(9)
  integer, parameter, public :: i8b = selected_int_kind(16)
  integer, parameter, public :: dp  = selected_real_kind(12,200)
   
  integer(kind=i4b),allocatable,dimension(:,:) :: xg       ! quantized grid position 
  integer(kind=i4b),allocatable,dimension(:,:) :: nbor     ! neighboring cells with the same level 
  integer(kind=i4b),allocatable,dimension(:,:) :: child    ! grid-id of 8 children cells
  integer(kind=i4b),allocatable,dimension(:)   :: parent   ! grid-id of a parent cell
  integer(kind=i4b),allocatable,dimension(:)   :: icell    ! cell-id of this grid
  integer(kind=i4b),allocatable,dimension(:)   :: level    ! level of this grid
  integer(kind=i4b),allocatable,dimension(:)   :: levelcell    ! level of this grid
  
  real   (kind=dp),allocatable,dimension(:,:)  :: xc      ! cell position in kpc
  real   (kind=dp),allocatable,dimension(:,:)  :: Vel     ! cell velocity
  real   (kind=dp),allocatable,dimension(:)    :: TT      ! Temperature
  real   (kind=dp),allocatable,dimension(:)    :: dd      ! density
  real   (kind=dp),allocatable,dimension(:)    :: dx2     ! dx/2 in kpc
  integer(kind=i4b),allocatable,dimension(:,:) :: qxc    ! quantized cell position 
   
  real   (kind=dp),allocatable,dimension(:)    :: Mach            ! Mach number of each cell
  real   (kind=dp),allocatable,dimension(:)    :: Vdiv         ! Velocity divergence
  real   (kind=dp),allocatable,dimension(:,:)  :: Tdir         ! Temperature gradient
  real   (kind=dp),allocatable,dimension(:,:)  :: Sdir         ! Temperature gradient
  real   (kind=dp),allocatable,dimension(:,:)  :: Vcurl        ! Velocity curl
  real   (kind=dp),allocatable,dimension(:)    :: mweight       ! Mass weight
  integer(kind=i4b),allocatable,dimension(:)   :: ShockID       ! Shock ID
  integer(kind=i4b),allocatable,dimension(:)   :: PreShock      ! PreID
  integer(kind=i4b),allocatable,dimension(:)   :: ParShock      ! Parent_ID
  integer(kind=i4b),allocatable,dimension(:)   :: PostShock     ! PostID
  real   (kind=dp),allocatable,dimension(:)    :: Shockdis      ! distance to the  shock 

  integer(kind=i4b),dimension(0:5)   ::  neighbors
  integer(kind=i4b),dimension(0:5)   ::  nid = (/12, 10, 4, 13, 15, 21/)


  integer(kind=i4b)  :: silent=0,ngridused,npart, mid, counts, mdiff
  integer(kind=i4b)  :: ct,ct1,ct2, case_ct(0:5), case_ct2(0:6)
  real(kind=dp) :: mindx, maxdx, mdif, Imsi_Mach, reff
  real(kind=dp) :: small_r = 1d-10

  real(kind=dp) :: xmi=0d0,ymi=0d0,zmi=0d0
  real(kind=dp) :: xori=0d0,yori=0d0,zori=0d0 
  real(kind=dp) :: xbor=0d0,ybor=0d0,zbor=0d0 
  real(kind=dp) :: xma=0d0,yma=0d0,zma=0d0
  real(kind=dp) :: xmid=0d0,ymid=0d0,zmid=0d0
 
  integer(kind=i4b),dimension(0:25)            :: i26,j26,k26
  integer(kind=i4b)                            :: qdx_root ! quantized size of the root grid
  integer(kind=i4b)                            :: ndim     ! dimension of the root grid
  integer(kind=i4b)                            :: ii, jdim, kdim
  integer(kind=i4b),dimension(0:2)             :: lref, rref
  integer(kind=i4b)                            :: ic0
  integer(kind=i4b)                            :: ndimq    ! dimension of the root grid
  integer(kind=i4b)                            :: ncell, ngrid

contains
subroutine TreeBuild2(pos,deltax,vv, Temp, den, ll)
  implicit none
  real(kind=8),  dimension(:,:), intent(in)  :: pos
  real(kind=8),  dimension(:),   intent(in)  :: deltax
  real(kind=8),  dimension(:,:), intent(in)  :: vv
  integer(kind=i4b) :: mlevel, sons(0:7),jj,kk, bid
  real(kind=8) :: Vavg, dir,dx2child, Tavg, weight, vecmag, imsi, Savg
  real(kind=8),  dimension(:),   intent(in)  :: Temp
  real(kind=8),  dimension(:),   intent(in)  :: den
  integer,dimension(:),intent(in)  :: ll

  ncell =count(deltax>1d-10)
  ngrid =ncell*2
  print*, 'Start with ', ncell
  allocate( xc        (0:ncell-1,0:2))
  allocate( Vel       (0:ncell-1,0:2))
  allocate( dx2       (0:ncell-1    ))
  allocate( TT        (0:ncell-1    ))
  allocate( dd        (0:ncell-1    ))
  allocate( qxc       (0:ncell-1,0:2))
  allocate( levelcell (0:ncell-1    ))
  allocate( xg     (0:ngrid-1, 0: 2) )
  allocate( nbor   (0:ngrid-1, 0:25) )
  allocate( child  (0:ngrid-1, 0: 7) )
  allocate( parent (0:ngrid-1      ) )
  allocate( level  (0:ngrid-1      ) )
  allocate( icell  (0:ngrid-1      ) )
  do ii=0,2
     xc(:,ii)=pos(1:ncell,ii+1)
     Vel(:,ii)=vv(1:ncell,ii+1)
  end do
  dx2(0:ncell-1) = deltax(1:ncell)/2d0
  TT(0:ncell-1)  = Temp(1:ncell)
  dd(0:ncell-1)  = den(1:ncell)
  levelcell(0:ncell-1)  = ll(1:ncell)
  xma = maxval(xc(:,0)+dx2)
  yma = maxval(xc(:,1)+dx2)
  zma = maxval(xc(:,2)+dx2)
  xmi = minval(xc(:,0)-dx2)
  ymi = minval(xc(:,1)-dx2)
  zmi = minval(xc(:,2)-dx2)
  mid = -1
  maxdx  = maxval(dx2)*2d0
  mindx  = minval(dx2)*2d0

  xori = floor(xmi/maxdx) * maxdx
  yori = floor(ymi/maxdx) * maxdx
  zori = floor(zmi/maxdx) * maxdx
 
  xbor = ceiling(xma/maxdx) * maxdx
  ybor = ceiling(yma/maxdx) * maxdx
  zbor = ceiling(zma/maxdx) * maxdx

  if (xbor-xori .ge. ybor-yori .and. xbor-xori .ge. zbor-zori) then 
     mdif=xbor-xori 
     mid =0
  elseif (ybor-yori .gt. zbor-zori) then
     mdif=ybor-yori
     mid =1
  else
     mdif=zbor-zori 
     mid =2    
  endif       

  icell  = -99
  parent = -99
  child  = -99
  nbor   = -99
  xg     = -99
  level  = -99

  qdx_root = 2**(maxval(levelcell)-minval(levelcell))
  ndim     = 2**ceiling(alog(real(mdif / maxdx)) / alog(2.0))
  mdif     = float(ndim)*maxdx  !mdif + maxval(dx2)*2d0 * float(mdiff)
  ndimq    = ndim*ndim*ndim
  print*, qdx_root, ndim, mdif , int( (mdif/(maxval(dx2)*2d0)))

  qxc(:,0) = nint((xc(:,0)-dx2-xori)/mindx) !idn
  qxc(:,1) = nint((xc(:,1)-dx2-yori)/mindx)
  qxc(:,2) = nint((xc(:,2)-dx2-zori)/mindx)

  print*, maxval(qxc(:,0)),maxval(qxc(:,1)),maxval(qxc(:,2))
  print*, minval(qxc(:,0)),minval(qxc(:,1)),minval(qxc(:,2))
 
  call identify_and_link_grids
  write(*,*) " Identified and linked grids, ", ngridused
  write(*,*) " Used cell # =  ", count(icell>-1)

  call gather_neighboring_grids
  mlevel = maxval(level)
  ct = 0
  write(*,*) " Tree Structure Ready"
  print*,'=========================================================='
  allocate(Mach      (0:ncell-1))
  allocate(Vdiv      (0:ncell-1))
  allocate(mweight   (0:ncell-1))
  allocate(Vcurl     (0:ncell-1,0:2))
  allocate(Tdir      (0:ncell-1,0:2))
  allocate(ShockID   (0:ncell/5))
  allocate(Shockdis  (0:ncell-1))
  allocate(PreShock  (0:ncell-1))
  allocate(ParShock  (0:ncell-1))
  allocate(PostShock (0:ncell-1))

  Mach = -1
  Vdiv = 0
  Vcurl = 0
  ShockID= -1
  Shockdis  = -1 
  PostShock = -1
  PreShock  = -1
  ParShock  = -1
  ct  =0 
  ct1 =0 
  !nid = (/12, 10, 4, 13, 15, 21/)
  do ii = ndimq,ngrid-1
     ic0 = icell(ii)
     if (ic0 .lt. 0) cycle
     if (nbor(ii,nid(0)) .lt. ndimq .or. nbor(ii,nid(1)) .lt. ndimq .or.nbor(ii,nid(2)) .lt. ndimq .or. &
     & nbor(ii,nid(3)) .lt. ndimq .or.nbor(ii,nid(4)) .lt. ndimq .or.nbor(ii,nid(5)) .lt. ndimq) then 
       cycle
     end if 
     do jdim = 0,5
        kdim = mod(jdim,3)
        dir  = (float(jdim-kdim)-1.5d0)/1.5d0 ! +1 or -1 
        if(icell(nbor(ii,nid(jdim))) .ge. 0) then 
               Vdiv(ic0) =Vdiv(ic0)+dir*(Vel(icell(nbor(ii,nid(jdim))),kdim)-Vel(ic0,kdim))/ &
     &         (dx2(ic0)+dx2(icell(nbor(ii,nid(jdim)))))
               imsi = TT(icell(nbor(ii,nid(jdim))))
               Tdir(ic0,kdim) =Tdir(ic0,kdim)+dir*(imsi-TT(ic0))/ &
     &         (dx2(ic0)+dx2(icell(nbor(ii,nid(jdim)))))
               imsi = imsi * dd(icell(nbor(ii,nid(jdim))))**(-2d0/3d0)
        else ! Has a child cell, no icell number
             sons = child(nbor(ii,nid(jdim)),:)
             Vavg = 0d0
             Tavg = 0d0 
             Savg = 0d0
             weight = 0d0 
             do jj = 0,1
               do kk = 0,1 
                 bid = int((-1d0*dir+1d0)/2d0)*2**kdim+int(jj*2**(mod(jdim+1,3)))+int(kk*2**(mod(jdim+2,3)))
                 if (sons(bid) .lt. 0) then 
                    Vdiv(ic0) = 0
                    goto 119
                 else if (icell(sons(bid)) .lt. 0) then 
                    !print*,'Weird...'
                    Vdiv(ic0) = 0
                    ct = ct + 1
                    goto 119
                 end if 
                 Vavg = Vavg + Vel(icell(sons(bid)),kdim)
                 Tavg = Tavg + TT(icell(sons(bid)))*dd(icell(sons(bid)))
                 weight = weight + dd(icell(sons(bid)))
                 dx2child = dx2(icell(sons(bid)))
               end do 
             end do
             Vavg = Vavg/4d0 
             Vdiv(ic0) =Vdiv(ic0)+dir*(Vavg-Vel(ic0,kdim))/ &
      &      (dx2(ic0)+dx2child)
             Tavg = Tavg/weight
             Tdir(ic0,kdim) =Tdir(ic0,kdim)+dir*(Tavg-TT(ic0))/(dx2(ic0)+dx2child) 
        end if 
     end do  
     vecmag = (Tdir(ic0,0)**2d0+Tdir(ic0,1)**2d0+Tdir(ic0,2)**2d0)**0.5d0
     do jdim = 0, 2
        Tdir(ic0,jdim) = Tdir(ic0,jdim)/vecmag
     end do
119  continue 
  end do  
  print*,'Divergence calculated'
  counts    = 0 ! Shock ID
  ct = 0
  do jj = 0, mlevel
     case_ct = 0 
     case_ct2 = 0 
     ct1 = 0
     do ii = ndimq,ngrid-1
        ic0 = icell(ii)
        if (ic0 .lt. 0) cycle
        if (level(ii) .ne. mlevel-jj) cycle
        if (Vdiv(ic0) .ge. 0) cycle
        ct1 = ct1+1
        call Shock_walk
     end do
     print*, jj, ct1
     !print*, case_ct
     !print*, case_ct2
  end do 
  write(*,*) " Shock Identification Finish, # = ", counts
192   print*,'=========================================================='

  deallocate(Vel)
  deallocate(dx2)
  deallocate(TT)
  deallocate(dd)
  deallocate(qxc)
  deallocate(xg)
  deallocate(nbor)
  deallocate(child)
  deallocate(parent)
  deallocate(level)
  deallocate(icell)
  deallocate(mweight)
  deallocate(Tdir)
  deallocate(ParShock )
  deallocate(PostShock )

end subroutine TreeBuild2
subroutine Shock_walk
    implicit none
    integer(kind=i4b) :: nstep, cstep, postid,preid, nn,ngrid,cgrid, nidx
    integer(kind=i4b), dimension(0:2)  :: pnew
    integer(kind=i4b), dimension(0:200) :: sid_rec
    real(kind=dp), dimension(0:2) :: xnew, xold
    real(kind=dp) :: Tpost,Tpre, T_ratio
    real(kind=dp) :: Dpost,Dpre, push 
    real(kind=dp),dimension(0:2) :: distance
    real(kind=dp),dimension(0:26) :: cicf  !Fractional contribution of neighbor+self 
    integer(kind=i4b) :: sons(0:7),jj,kk, bid, minid, postn
    real(kind=8) :: dir, dx2child, shock_lim=1d0, shock_dis, mindis,dis

    ! Shock should be thin, limit for identifying up/down stream
    shock_lim =5d0
    nn=0
    postn = 0 
    postid=-1
    preid =-1
    Tpost = 0d0
    Tpre  = 0d0
    Dpost = 0d0
    Dpre  = 0d0
    sid_rec = -1
    sid_rec(0) = ic0

    cgrid = ii
    cstep = icell(cgrid)
    shock_dis = 0d0
    xold  =  xc(cstep,:)

    do jdim=0,50  ! Arbitrary, typical shock identified after moving short distance
       push = 1.5d0
122    continue
       do kdim=0,2
           xnew(kdim) = xold(kdim) + Tdir(ic0,kdim)*dx2(cstep)*push
       end do
       pnew(0) = floor((xnew(0) -xc(cstep,0)+dx2(cstep))/(2d0*dx2(cstep)))
       pnew(1) = floor((xnew(1) -xc(cstep,1)+dx2(cstep))/(2d0*dx2(cstep)))
       pnew(2) = floor((xnew(2) -xc(cstep,2)+dx2(cstep))/(2d0*dx2(cstep)))
       nidx  = pnew(0)+1+3*(pnew(1)+1+(pnew(2)+1)*3)
       if (abs(pnew(0)) .gt. 1 .or. abs(pnew(1)) .gt. 1 .or. abs(pnew(2)) .gt. 1) then 
          print*,'Post ', jdim, pnew, cstep, nbor(cstep,nidx)
          stop
       end if 
       if (nidx .eq. 13) then 
          push = push + 0.1
          ! This should not happen, issue with Tdir
          if (push .gt. 4d0) then
            print*, 'Something wrong, too much push', Tdir(ic0,:),ic0 
            stop
          end if 
          goto 122
       end if 
       if (nidx .ge. 13) then
          nidx = nidx - 1 
       end if 

       ngrid = nbor(cgrid,nidx)
       ! Case 1: Hit boundary
       if (ngrid .lt. ndimq) then 
          case_ct(0) = case_ct(0) +1
          goto 110 !no cell 
       end if 

       nstep = icell(ngrid)
       ! Case 2: Encounter smaller cell 
       if (nstep .lt. 0) then
          case_ct(1) = case_ct(1) +1
          goto 110 !smaller cell 
       end if  

       ! Case 3: Better shock candidate in passag
       if (Vdiv(nstep) .lt. Vdiv(ic0)) then
          case_ct(2) = case_ct(2) +1
          goto 112 
       end if 
 
       Tpost = TT(nstep)
       Dpost = dd(nstep)

       ! Downstream identified: No more T, dens gradient 
       if ((Tpost-TT(cstep))*(Dpost-dd(cstep)) .le. 0d0) then  
          postid = nstep
          case_ct(3) = case_ct(3)+1
          exit
       end if 
       ! Downstream identified: No more converging flow
       if (Vdiv(nstep) .ge. 0) then
          postid = nstep
          case_ct(4) = case_ct(4) +1
          exit 
       end if  
       cgrid = ngrid
       cstep = icell(cgrid)
       xold(:)  = xnew(:)
       nn = nn +1
       sid_rec(nn) = cstep
       shock_dis = shock_dis + dx2(cstep)*push

       ! Issue: Moving too far
       if (shock_dis .gt. shock_lim) then 
          case_ct(5) = case_ct(5) +1
          goto 112 
       end if 
    end do
110 continue
    if (postid .lt. 0) goto 112 
    if (nn .lt. 1) goto 112 
    postn = nn

    ! Pre_shock 
    cgrid = ii
    cstep = icell(cgrid)
    xold(:) =  xc(cstep,:)
    shock_dis = 0d0 
    do jdim=0,50
       push = 2d0
121    continue 
       do kdim=0,2
           xnew(kdim) = xold(kdim) - Tdir(ic0,kdim)*dx2(cstep)*push
       end do
       pnew(0) = floor((xnew(0) -xc(cstep,0)+dx2(cstep))/(2d0*dx2(cstep)))
       pnew(1) = floor((xnew(1) -xc(cstep,1)+dx2(cstep))/(2d0*dx2(cstep)))
       pnew(2) = floor((xnew(2) -xc(cstep,2)+dx2(cstep))/(2d0*dx2(cstep)))
       nidx  = pnew(0)+1+3*(pnew(1)+1+(pnew(2)+1)*3)
       if (abs(pnew(0)) .gt. 1 .or. abs(pnew(1)) .gt. 1 .or. abs(pnew(2)) .gt. 1) then 
          print*,'pre', jdim, pnew
          stop
       end if 
       if (nidx .eq. 13) then 
          push = push + 0.1
          if (push .gt. 4d0) then
            print*, 'Somthing wrong, too much pushed (Pre)' , Tdir(ic0,:), ic0
            stop
          end if 
          goto 121
       end if 
       if (nidx .ge. 13) then
          nidx = nidx - 1 
       end if 
       ngrid = nbor(cgrid,nidx)
       if (ngrid .lt. ndimq) then 
          case_ct2(0) = case_ct2(0) +1
          goto 111 !no cell 
       end if 
       nstep = icell(ngrid)
       if (nstep .lt. 0) then
          case_ct2(1) = case_ct2(1) +1
          goto 111 !no cell 
       end if 

       if (Vdiv(nstep) .lt. Vdiv(ic0)) then !goto 111 ! Better shock candidate in passage
          case_ct2(2) = case_ct2(2) +1
          goto 112
       end if 
       
       if (TT(nstep) .le. 1d4) then
          if (nn .le. 2 .or. Tpre .lt. 1d4) goto 112
          nn = nn - 1 
          preid = cstep
          case_ct2(6) = case_ct2(6) + 1 
          exit
       end if 

       Tpre = TT(nstep)
       Dpre = dd(nstep)

       if ((Tpre-TT(cstep))*(Dpre-dd(cstep)) .le. 0d0) then  
          case_ct2(3) = case_ct2(3) +1
          preid = nstep
          exit 
       end if 
       if (Vdiv(nstep) .ge. 0d0) then
          case_ct2(4) = case_ct2(4) +1
          preid = nstep
          exit 
       end if 
       cgrid = ngrid
       cstep = icell(cgrid)
       xold(:) = xnew(:)
       nn = nn+1
       sid_rec(nn) = cstep
       shock_dis = shock_dis + dx2(cstep)*push 
       if (shock_dis .gt. shock_lim) then 
          case_ct2(5) = case_ct2(5) +1
          !print*, 'Wrong, too large'
          goto 112 
       end if 
    end do

111 continue
    if (preid .lt. 0) goto 112 
    if (nn-postn .lt. 1) goto 112 ! Need to check at least one more cell  
    T_ratio = Tpost/Tpre
    if (T_ratio .lt. 1) goto 112
    if (Dpost/Dpre .lt. 1) goto 112 
    Imsi_Mach=(((1.6d1*T_ratio-1.4d1)+((1.6d1*T_ratio-1.4d1)**2d0+6d1)**(0.5d0))/1d1)**(0.5d0)
    if (Imsi_Mach .gt. 100000) then
       print*, '[Warning] Unrealistic Mach number = ', Imsi_Mach ,' Discarding cell'
       goto 112
    end if
    if (Imsi_Mach .lt. 1.3) goto 112

    do kdim=0,nn
       if(ParShock(sid_rec(kdim)) .gt. 0) then 
          if (Imsi_Mach .lt. Mach(ShockID(ParShock(sid_rec(kdim))))) cycle 
       end if 
       Mach     (sid_rec(kdim))   = Imsi_Mach
       PreShock (sid_rec(kdim))   = preid 
       PostShock(sid_rec(kdim))   = postid
       ParShock(sid_rec(kdim)) = counts
       Mach(sid_rec(kdim))     = Imsi_Mach
       if (kdim .le. postn) then 
          shock_dis = 0d0 
          shock_dis = shock_dis + (xc(ic0,0)-xc(sid_rec(kdim),0))**2d0
          shock_dis = shock_dis + (xc(ic0,1)-xc(sid_rec(kdim),1))**2d0
          shock_dis = shock_dis + (xc(ic0,2)-xc(sid_rec(kdim),2))**2d0
          Shockdis (sid_rec(kdim)) = shock_dis**0.5d0
       end if 
    end do 
    Shockdis (ic0)   = 0d0 
    ShockID(counts) = ic0 
    counts = counts +1 
112 continue 
end subroutine Shock_walk
subroutine cic_values(xref,cloudsize, cicf)
    implicit none
    real(kind=dp),dimension(0:26) :: cicf
    real(kind=dp),dimension(0:2)  :: xref, xver
    real(kind=dp) :: cloudsize,dx, dy,dz 
    integer(kind=i4b)  :: i,j,k, idx, idd
    cicf = 0d0
    idd  = icell(ii)
    do i =0,1
    do j =0,1
    do k =0,1
       ! if (i.eq.0 .and. j.eq.0 .and. k.eq.0) cycle
       ! box verticies
       xver(0) = xref(0)+2d0*(float(i)-0.5d0)*cloudsize -xc(idd,0)
       xver(1) = xref(1)+2d0*(float(j)-0.5d0)*cloudsize -xc(idd,1)
       xver(2) = xref(2)+2d0*(float(k)-0.5d0)*cloudsize -xc(idd,2)
       idx = floor(xver(0))+1+3*(floor(xver(1))+1+(floor(xver(2))+1)*3)
       if (idx .eq. 13) then 
       dx = abs(xref(0)-(xc(idd,0)-2d0*(float(i)-0.5d0)*dx2(idd)))/cloudsize
       dy = abs(xref(1)-(xc(idd,1)-2d0*(float(j)-0.5d0)*dx2(idd)))/cloudsize
       dz = abs(xref(2)-(xc(idd,2)-2d0*(float(k)-0.5d0)*dx2(idd)))/cloudsize
       cicf(26) = dx*dy*dz 
       cycle 
       endif 
       if (idx .gt. 13) idx = idx -1 ! Remove i,j,k = 0
       dx = abs(xref(0)-(xc(icell(nbor(ii,idx)),0)-2d0*(float(i)-0.5d0)*dx2(icell(nbor(ii,idx)))))/cloudsize
       dy = abs(xref(1)-(xc(icell(nbor(ii,idx)),1)-2d0*(float(j)-0.5d0)*dx2(icell(nbor(ii,idx)))))/cloudsize
       dz = abs(xref(2)-(xc(icell(nbor(ii,idx)),2)-2d0*(float(k)-0.5d0)*dx2(icell(nbor(ii,idx)))))/cloudsize
       if (cicf(idx) .gt. 0 .or. dx .gt. 1d0 .or. dy .gt. 1d0 .or. dz .gt. 1d0) then 
          print*, 'offset wrong', idx,cicf, dx, dy, dz 
       end if 
       cicf(idx) = dx*dy*dz
    end do 
    end do 
    end do 
end subroutine
subroutine identify_and_link_grids
    implicit none 
    integer(kind=i4b)  :: i,j,k
    integer(kind=i4b)  :: igrid,idx, minv(0:2), maxv(0:2)
    integer(kind=i4b),dimension(0:ndim-1,0:ndim-1,0:ndim-1) :: h3d
    integer(kind=i4b),dimension(0:ndim*ndim*ndim+ncell)     :: ric
    integer(kind=i4b),dimension(0:25) :: ilbnd,jlbnd,klbnd,irbnd,jrbnd,krbnd
    integer(kind=i4b),dimension(0:25) :: ibound,jbound,kbound
    integer(kind=i4b),dimension(:),allocatable :: icellsub
    integer(kind=i4b),dimension(0:2) :: ile, ire
    do i=0,2 
       maxv(i) = 2**ceiling(alog(float(maxval(qxc(:,mid))))/alog(2.))
       !2**nint(alog(float(maxval(qxc(:,mid))))/alog(2.))
       minv(i) = 0
    end do 

    call hist_3d (ncell,qxc(:,0),qxc(:,1),qxc(:,2),ndim,minv,maxv, h3d, ric)
    i26 = (/-1,+0,+1, -1,+0,+1, -1,+0,+1, -1,+0,+1, -1,+1, -1,+0,+1, -1,+0,+1, -1,+0,+1, -1,+0,+1/)
    j26 = (/-1,-1,-1, +0,+0,+0, +1,+1,+1, -1,-1,-1, +0,+0, +1,+1,+1, -1,-1,-1, +0,+0,+0, +1,+1,+1/)
    k26 = (/-1,-1,-1, -1,-1,-1, -1,-1,-1, +0,+0,+0, +0,+0, +0,+0,+0, +1,+1,+1, +1,+1,+1, +1,+1,+1/)

    ! this is to account for grids at edge
    ! by subtracting a large number, we will be able to get an idea why there is no children
    ilbnd = (/1,0,0, 1,0,0, 1,0,0, 1,0,0, 1,0, 1,0,0, 1,0,0, 1,0,0, 1,0,0/)
    irbnd = (/0,0,1, 0,0,1, 0,0,1, 0,0,1, 0,1, 0,0,1, 0,0,1, 0,0,1, 0,0,1/)
    jlbnd = (/1,1,1, 0,0,0, 0,0,0, 1,1,1, 0,0, 0,0,0, 1,1,1, 0,0,0, 0,0,0/)
    jrbnd = (/0,0,0, 0,0,0, 1,1,1, 0,0,0, 0,0, 1,1,1, 0,0,0, 0,0,0, 1,1,1/)
    klbnd = (/1,1,1, 1,1,1, 1,1,1, 0,0,0, 0,0, 0,0,0, 0,0,0, 0,0,0, 0,0,0/)
    krbnd = (/0,0,0, 0,0,0, 0,0,0, 0,0,0, 0,0, 0,0,0, 1,1,1, 1,1,1, 1,1,1/) 
    
    igrid = ndimq 
    do i=0,ndim-1
       ibound = 0
       if (i.eq.0) then 
           ibound = -2*ndimq*ilbnd
       else if (i.eq.ndim-1) then
           ibound = -2*ndimq*irbnd
       endif

       do j=0,ndim-1
          jbound = 0
          if (j.eq.0) then 
             jbound = -2*ndimq*jlbnd
          else if (j.eq.ndim-1) then
             jbound = -2*ndimq*jrbnd
          endif

          do k=0,ndim-1
             kbound = 0
             if (k.eq.0) then 
                kbound = -2*ndimq*klbnd
             else if (k.eq.ndim-1) then
                 kbound = -2*ndimq*krbnd
             endif
             idx = i + ndim*(j+ndim*k)
             nbor (idx,:) = (i+i26) + ndim*((j+j26)+ndim*(k+k26))+ibound+jbound+kbound
             xg   (idx,0) = qdx_root*i!left-bound value
             xg   (idx,1) = qdx_root*j!left-bound value
             xg   (idx,2) = qdx_root*k!left-bound value
             level(idx  ) = 0
             if (h3d(i,j,k) .eq. 0) then 
                ! idx record start from ndim^3, no need to unrecord others 
                cycle
             end if 
             if (h3d(i,j,k).eq.1) then 
                icell(idx)   = ric(ric(idx))
                child(idx,:) = -1 
             else 
                icell(idx)   = -1
                allocate(icellsub(0:h3d(i,j,k)-1))
                icellsub = ric(ric(idx):ric(idx+1)-1)
                ile  = (/i,j,k/)*qdx_root
                ire  = (/i,j,k/)*qdx_root + qdx_root 
                call RecursiveSplit (igrid, h3d(i,j,k), icellsub, ile, ire, qdx_root/2, idx)
                deallocate(icellsub) 
             endif 
          enddo
        enddo 
    enddo
    ngridused = count(icell>-10)
end subroutine identify_and_link_grids
subroutine hist_3d (nxyz,x,y,z,nbin,minv,maxv,h3d,ri)
    implicit none
    integer(kind=i4b),intent(in) :: nxyz,nbin
    integer(kind=i4b),intent(in) :: minv(0:2),maxv(0:2)
    integer(kind=i4b),intent(in), dimension(0:nxyz-1) :: x, y, z
    integer(kind=i4b),intent(inout),dimension(0:nbin-1,0:nbin-1,0:nbin-1) :: h3d
    integer(kind=i4b),intent(inout),dimension(0:nxyz+nbin*nbin*nbin) :: ri  ! reverse indices
    integer(kind=i4b) :: i,j,k,ic,dxhere,idx,ista, ct

    idx=0
    !-----------------------------------------------
    ! count the number of cells within grids
    !-----------------------------------------------
    dxhere = (maxv(0)-minv(0))/nbin  ! should be exactly an integer
    ri  = -1
    h3d = 0
    ct = 0 
    !print*, maxv, minv, nbin, dxhere
    do ic=0,nxyz-1
       i = (x(ic)-minv(0))/dxhere
       j = (y(ic)-minv(1))/dxhere
       k = (z(ic)-minv(2))/dxhere
       h3d(i,j,k)=h3d(i,j,k)+1
       ct = ct +1 
    enddo
    !-------------------------------------------------
    ! prepare reverse_inverse indices for indexing
    !-------------------------------------------------
    ista = nbin*nbin*nbin+1 ! the first nbin**3+1 elements are used for indexing
    ct =0 
    do k=0,nbin-1
       do j=0,nbin-1
          do i=0,nbin-1
              idx = i+nbin*(j+k*nbin)
              if(h3d(i,j,k).gt.0)then
                 ri(idx) = ista
                 ista    = ista + h3d(i,j,k)
                 ct = ct + h3d(i,j,k)
              else
                 ri(idx) = ista
              endif
          enddo
       enddo
    enddo
    ri(idx+1) = ista
    !-------------------------------------------------
    ! actual part that puts cells into ri
    !-------------------------------------------------
    h3d = 0
    do ic=0,nxyz-1
       i = (x(ic)-minv(0))/dxhere
       j = (y(ic)-minv(1))/dxhere
       k = (z(ic)-minv(2))/dxhere
       idx = ri(i+nbin*(j+k*nbin))+h3d(i,j,k)
       ri(idx) = ic
       h3d(i,j,k)=h3d(i,j,k)+1 
    enddo
end subroutine hist_3d
recursive subroutine RecursiveSplit (igrid, ncellsub, icellsub, ile, ire, dxnow, imom) 
    implicit none
    integer(kind=i4b) :: ncellsub,dxnow,igrid,imom
    integer(kind=i4b) :: ncellsubsub,imomnew,imsi
    integer(kind=i4b),dimension(:),allocatable :: icellsubsub
    integer(kind=i4b),dimension(0:2) :: ile, ire, ilenew, irenew
    integer(kind=i4b),dimension(0:ncellsub-1) :: icellsub
    integer(kind=i4b),dimension(0:1,0:1,0:1)  :: h3d
    integer(kind=i4b),dimension(0:8+ncellsub) :: ric
 
    integer :: i,j,k,idx
    ! prepare for a sub-oct
    imsi = 2
    call hist_3d (ncellsub, qxc(icellsub,0),qxc(icellsub,1),qxc(icellsub,2), 2, ile, ire, h3d, ric)
    do i=0,1
        do j=0,1
            do k=0,1
                idx = i+j*2+k*4
                if (h3d(i,j,k) .eq. 0) then 
                   cycle 
                end if 
                child(imom,idx) = igrid
                parent(igrid)   = imom
                level(igrid)    = nint(alog(real(qdx_root/dxnow))/alog(2.))

                ilenew          = (/i,j,k/)*dxnow + ile
                irenew          = (/i,j,k/)*dxnow + ile + dxnow
  
                xg(igrid,0)     = ilenew(0) 
                xg(igrid,1)     = ilenew(1) 
                xg(igrid,2)     = ilenew(2)
            
                if (h3d (i,j,k).eq.1) then  ! if one cell is relevant, bookkeep this 
                    icell(igrid) = icellsub(ric(ric(idx)))
                    child(igrid,:) = -1
                    igrid=igrid+1
                else
                    icell(igrid) = -1
                    ncellsubsub = h3d (i,j,k)
                    allocate( icellsubsub (0:ncellsubsub-1) ) 
                    icellsubsub = icellsub(ric(ric(idx):ric(idx+1)-1))
                    imomnew = igrid 
                    igrid=igrid+1
                    call RecursiveSplit(igrid,ncellsubsub,icellsubsub,ilenew,irenew,dxnow/2,imomnew)
                    deallocate(icellsubsub)
                endif

            enddo
        enddo
    enddo
end subroutine RecursiveSplit
subroutine gather_neighboring_grids
    implicit none
    integer(kind=i4b) :: ig,imom,dx_parent,ile,jle,kle,sons(0:7)
    integer(kind=i4b) :: ile_parent,jle_parent,kle_parent,imom8(0:1,0:1,0:1)
    integer(kind=i4b) :: iroot,jroot,kroot,dx,dy,dz,igrid,dxlev
    integer(kind=i4b) :: ii,jj,kk,igrid2,igrid_mom, irec
    integer(kind=i4b) :: idir,jdir,kdir,lev_parent,i,j,k,lev,soni
    integer(kind=i4b) :: imin,jmin,kmin,isub,ipar,jpar,kpar, ct
    integer(kind=i4b) :: i_which_son,j_which_son,k_which_son,ijk_which,ison_here
    integer(kind=i4b),dimension(0:25) :: inei26,jnei26,knei26
    logical         :: oki,okj,okk
    ct = 0 
do_ig:  do ig = ndimq, ngridused-1

        imom = parent(ig)
        sons = child (imom,:)

        imin   = minloc( abs(sons-ig),dim=1) - 1 ! Range 0 - 7
        kdir   = imin/4      
        jdir   = (imin - kdir*4)/2 
        idir   = imin - kdir*4 - jdir*2 
     
        ! find the left edge of the left-bottom-most parent grid
        lev_parent = level(imom)
        dx_parent  = qdx_root / 2**lev_parent
        ile_parent = xg(imom,0) + (idir-1)*dx_parent 
        jle_parent = xg(imom,1) + (jdir-1)*dx_parent 
        kle_parent = xg(imom,2) + (kdir-1)*dx_parent 
        imom8 = -1
        do i=0,1
            oki = .true.
            ile = ile_parent + i*dx_parent
            iroot = ile / qdx_root
            if (ile.lt.0) oki = .false.
            if (ile.ge.(ndim*qdx_root)) oki = .false.
        do j=0,1
            okj = .true.
            jle = jle_parent + j*dx_parent
            jroot = jle / qdx_root
            if (jle.lt.0) okj = .false.
            if (jle.ge.(ndim*qdx_root)) okj = .false.
        do k=0,1
            okk = .true.
            kle = kle_parent + k*dx_parent
            kroot = kle / qdx_root
            if (kle.lt.0) okk = .false.
            if (kle.ge.(ndim*qdx_root)) okk = .false.
   
            dx = ile - iroot*qdx_root
            dy = jle - jroot*qdx_root     
            dz = kle - kroot*qdx_root     
  
            igrid = iroot + jroot*ndim + kroot*ndim*ndim
            if (oki.and.okj.and.okk) then
                do lev=1,lev_parent
                    dxlev = qdx_root/2**lev
                    ii    = dx/dxlev
                    jj    = dy/dxlev
                    kk    = dz/dxlev
                    igrid2 = child(igrid,ii+jj*2+kk*4)
                    dx    = dx - ii*dxlev 
                    dy    = dy - jj*dxlev 
                    dz    = dz - kk*dxlev
                    if ((icell(igrid).ge.0).and.(igrid2.lt.0))then
                        goto 101
                    endif
                    if (igrid2 .lt. -10)  then 
                       goto 102
                    end if 
                    igrid = igrid2
                enddo
101             imom8(i,j,k) = igrid
102             continue
            endif
        enddo
        enddo
        enddo
        inei26 = idir+i26
        jnei26 = jdir+j26 
        knei26 = kdir+k26 
  
        imin   = minval(inei26)*2 !either -2 or 0
        jmin   = minval(jnei26)*2
        kmin   = minval(knei26)*2
    
do_isub:do isub=0,25
            ipar = (inei26(isub)-imin)/2 ! for rounding error
            jpar = (jnei26(isub)-jmin)/2
            kpar = (knei26(isub)-kmin)/2
            igrid_mom = imom8(ipar,jpar,kpar)
            if (igrid_mom .lt.0) then 
               ct = ct +1 
            end if 
            if (igrid_mom.ge.0) then
                i_which_son = mod(abs(inei26(isub)),2)
                j_which_son = mod(abs(jnei26(isub)),2)
                k_which_son = mod(abs(knei26(isub)),2)
                ijk_which   = i_which_son+j_which_son*2+k_which_son*4
                ison_here   = child(igrid_mom,ijk_which)
                if (ison_here.lt.0) ison_here=igrid_mom
                nbor(ig,isub) = ison_here
            endif
        enddo do_isub
     enddo do_ig  
end subroutine gather_neighboring_grids
end module

