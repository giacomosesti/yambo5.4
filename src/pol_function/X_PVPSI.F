! License-Identifier: GPL
!
! Copyright (C) 2013 The Yambo Team
!
! Authors (see AUTHORS file for details): GS
!
function X_PVPSI(Vpert,X,Xw,Xo_scatt)
 use pars,          ONLY:SP 
 use wave_func,     ONLY:WF
 use R_lattice,     ONLY:qindx_X,bz_samp,G_m_G
 use D_lattice,     ONLY:DL_vol
 use collision_el,  ONLY:elemental_collision 
 use X_m,           ONLY:X_cols,X_rows,Vpert,X_PVPSI
 !
 ! Work Space
 !
 integer  :: ig1,ig2,ig3,iw,il,ib,i_spinor,iv,isc
 type(elemental_collision), target :: Xo_scatt
 !
 complex(SP), pointer DEV_ATTR :: Xo_scatt_rhotw_p(:)
 complex(SP), pointer DEV_ATTR :: WF_p(:,:,:) 
 complex(SP), pointer DEV_ATTR :: Xo_rhotw_p(:)
 complex(SP), pointer DEV_ATTR :: X_PVPSI_p(:,:,:,:)
 !
 Xo_scatt_rhotw_p => DEV_VAR(Xo_scatt%rhotw)
 WF_p => DEV_VAR(WF%c)
 X_PVPSI=0
 X_PVPSI_p => DEV_VAR(WF%c)
 !
 do ib=1,X%nb
  do i_spinor=1,2     
   !
   ! first term (from delta function)
   !
   !DEV_ACC_DEBUG data present(V_pert,WF_p)
   !DEV_ACC parallel collapse(2) loop private(ig3,iw)
   !DEV_CUF kernel do(2) <<<*,*>>>
   !DEV_OMPGPU target map(present,alloc:V_pert,WF_p)
   !DEV_OMPGPU teams loop collapse(2) private(ig3,iw)
   !DEV_OMP parallel do default(shared), collapse(2), private(ig1,ig2,ig3,iw)
   do ig2=X_cols(1),X_cols(2)
    do ig1=X_rows(1),X_rows(2)
     do iw=1,Xw%n_freqs
      do ig3=1,X%ng
        X_PVPSI(ig1,ig2,iw,ib)=X_PVPSI(ig1,ig2,iw,ib)-1/DL_vol*WF_p(G_m_G(ig1,ig3),i_spinor,ib)*V_pert(ig3,ig2)
      end do
     end do 
    end do  
   end do
   !DEV_OMPGPU end target
   !DEV_ACC_DEBUG end data   
   !
   ! second term (Projector on all valence bands)
   ! how with metallic bands? (unclear at the moment)
   !
   Xo_scatt%is = (/ib,1,1,i_spinor/)
   Xo_scatt%qs = (/1,1,1/)
   do iv=1,Xen%nbf
    !
    Xo_scatt%os = (/iv,1,1,i_spinor/)
    call scatter_Bamp_gpu(Xo_scatt)
    call devxlib_memcpy_d2d(rhotw_save,Xo_scatt_rhotw_p)
    !
#ifdef _GPU
   !
   !DEV_ACC_DEBUG data present(V_pert,Xo_scatt_rhotw_p,WF_p)
   !DEV_ACC parallel loop collapse(2) private(ig3,iw)
   !DEV_CUF kernel do(2) <<<*,*>>>
   !DEV_OMPGPU target map(present,alloc:V_pert,Xo_scatt_rhotw_p,WF_p)
   !DEV_OMPGPU teams loop collapse(2) private(ig3,iw)
   !DEV_OMP parallel do default(shared), private(ig1,ig2,ig3,iw), collapse(2)
function X_PVPSI(Vpert,X,Xw,Xo_scatt)
 use wave_func,     ONLY:WF
 use R_lattice,     ONLY:qindx_X,bz_samp,G_m_G
 use X_m,           ONLY:X_cols,X_rows
 !
 ! Work Space
 !
 integer  :: ig1,ig2,ig3,iw,il,ib,i_spinor,iv,isc
 type(elemental_collision), target :: Xo_scatt
 !
 complex(SP), pointer DEV_ATTR :: Xo_scatt_rhotw_p(:)
 complex(SP), pointer DEV_ATTR :: WF_p(:,:,:)
 complex(SP), pointer DEV_ATTR :: Xo_rhotw_p(:)
 complex(SP), pointer DEV_ATTR :: V_pert_p(:,:)
 complex(SP), pointer DEV_ATTR :: X_temp(:,:,:)
 !
 Xo_scatt_rhotw_p => DEV_VAR(Xo_scatt%rhotw)
 WF_p => DEV_VAR(WF%c)
 V_pert_p => DEV_VAR(V_pert)
 X_PVPSI=0
 !
 !$DEV_OMP parallel do default(shared), private(ig1,ig2,ig3,i_spinor,ib,iv,iw,Xo_scatt,Xo_scatt_rhotw_p)
 do ib=1,X%nb
  do i_spinor=1,2
   !
   ! first term (from delta function)
   !
   !DEV_ACC_DEBUG data present(V_pert,WF_p)
   !DEV_ACC parallel collapse(2) loop private(ig3,iw)
   !DEV_CUF kernel do(2) <<<*,*>>>
   !DEV_OMPGPU target map(present,alloc:V_pert,WF_p)
   !DEV_OMPGPU teams loop collapse(2) private(ig3,iw)
   !DEV_OMP parallel do default(shared), collapse(2), private(ig1,ig2,ig3,iw)
   do ig2=X_cols(1),X_cols(2)
    do ig1=X_rows(1),X_rows(2)
     do iw=1,Xw%n_freqs
      do ig3=1,X%ng
        tmp=tmp-1/DL_vol*WF_p(G_m_G(ig1,ig3),i_spinor,ib)*V_pert_p(ig3,ig2)
      end do
      X_PVPSI(ig1,ig2,iw,ib) = tmp
     end do
    end do
   end do
   !DEV_OMPGPU end target
   !DEV_ACC_DEBUG end data   
   !
    do iw=1,Xw%n_freqs
     do ig2=X_cols(1),X_cols(2)
      do ig1=X_rows(1),X_rows(2)
       do ig3=1,X%ng
         X_temp(ig1,ig2,iw)=X_temp(ig1,ig2,iw)+1/DL_vol*WF_p(ig1,i_spinor,iv)*V_pert_p(ig3,ig2)*Xo_scatt_rhotw_p(ig3)
       end do
      end do
     end do
    end do
    !
    X_PVPSI(X_rows(1):X_rows(2),X_cols(1):X_cols(2),iw,ib) = X_PVPSI(X_rows(1):X_rows(2),X_cols(1):X_cols(2),iw,ib) + X_temp(:,:,iw)
    !
    !DEV_OMPGPU end target
    !DEV_ACC_DEBUG end data   
    !
   end do
  end do 
 end do

end function


function V_pert(X,il)
 use pars,          ONLY:SP        
 use R_lattice,     ONLY:bz_samp,bare_qpg
 use X_m,           ONLY:X_cols,X_rows,V_pert
 use D_lattice,     ONLY:DL_vol
 !
 ! Work Space
 !
 integer  :: ig1,ig2,ig3,iw,il,ib,i_spinor
 !
 V_pert=0
 !
 !$DEV_OMP parallel do default(shared), private(ig1,iw)
 do ig1=1,X%ng
  do iw=1,Xw%n_freqs
   V_pert(ig1,ig1,iw)=1/bare_qpg(1,ig1)**2
  enddo
 end do
 !$DEV_OMP end parallel  do
 !
 if il==1 goto 100
 !
 !$DEV_OMP parallel do default(shared), collapse(2), private(ig1,ig2,ig3,iw)
 do ig2=X_cols(1),X_cols(2)
  do ig1=X_rows(1),X_rows(2)
   do iw=1,Xw%n_freqs
    do ig3=1,X%ng
       V_pert(ig1,ig2,iw)=V_pert(ig1,ig2,iw)+(1.0/DL_vol)/bare_qpg(1,ig1)**2*X_par(ig1,ig2,iw)
    end do
   end do 
  end do
 end do
 !$DEV_OMP end parallel do

100 end function
