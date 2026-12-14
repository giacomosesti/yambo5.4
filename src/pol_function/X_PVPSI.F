! License-Identifier: GPL
!
! Copyright (C) 2013 The Yambo Team
!
! Authors (see AUTHORS file for details): GS
!
!
! Calculate the quantity -PcV|Psi> in reciprocal space
!
subroutine XPVPSI(X,Xw,Xen,Xo_scatt)
 use pars,          ONLY:SP 
 use wave_func,     ONLY:WF,wf_ng
 use matrix,        ONLY:PAR_matrix
 use electrons,     ONLY:levels,n_sp_pol
 use frequency,     ONLY:w_samp
 use R_lattice,     ONLY:qindx_X,bz_samp,G_m_G
 use D_lattice,     ONLY:DL_vol
 use collision_el,  ONLY:elemental_collision 
 use X_m,           ONLY:X_t,X_cols,X_rows,X_PVPSI,V_pert
 !
#include<dev_defs.h>
#include<y_memory.h>
 !
 ! Work Space
 !
 type(levels)         :: Xen 
 type(X_t)            :: X
 type(w_samp)         :: Xw
 !
 integer      :: ig1,ig2,ig3,ig_temp,iw,il,ib,i_spinor,iv,isc
 !integer      :: GmG_T(X%ng,1:X_rows(2)-X_rows(1)+1),ng_GmG
 complex(SP)  :: tmp
 type(elemental_collision), target :: Xo_scatt
 !
 complex(SP), pointer DEV_ATTR :: Xo_scatt_rhotw_p(:)
 complex(SP), pointer DEV_ATTR :: WF_p(:,:,:) 
 !complex(SP), allocatable, target      :: WF_pad(:)
 complex(SP), pointer DEV_ATTR :: V_pert_p(:,:,:)
 complex(SP) DEV_ATTR, allocatable :: X_temp(:,:,:)
 !
 print *,'started computing X_PVPSI'
 call flush()
 !
 Xo_scatt_rhotw_p => DEV_VAR(Xo_scatt%rhotw)
 V_pert_p => DEV_VAR(V_pert)
 !
 X_PVPSI=0
 YAMBO_ALLOC_GPU(X_temp,(X_rows(1):X_rows(2),X_cols(1):X_cols(2),1:Xw%n_freqs))
 !
 !ng_GmG = maxval(G_m_G)  
 !
 !AMBO_ALLOC(WF_pad,(ng_GmG,n_sp_pol,maxval(Xen%nbf)))
 !
 ! WF_pad = (0._SP,0._SP)
 !GmG_T = transpose(G_m_G(X_rows(1):X_rows(2), 1:X%ng)) 
 !
 !WF_pad(1:min(wf_ng,ng_GmG),:,:) = WF%c(1:min(wf_ng,ng_GmG),:,:)
 WF_p => DEV_VAR(WF%c)
 !
 do ib=1,X%ib(2)-X%ib(1)+1
  do i_spinor=1,n_sp_pol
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
      !
      tmp=0._SP
      !
      do ig3=1,X%ng
         !ig_temp=GmG_T(ig3,ig1-X_rows(1)+1)
         ig_temp=G_m_G(ig3,ig1)
         !if (ig_temp .le. maxval(G_m_G)) then 
         X_PVPSI(ig1,ig2,iw,ib)=tmp-1._SP/DL_vol*WF_p(ig_temp,i_spinor,ib)*V_pert_p(ig3,ig2,iw)
         !end if
      end do
      !
      X_PVPSI(ig1,ig2,iw,ib)=X_PVPSI(ig1,ig2,iw,ib)+tmp
      !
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
   X_temp=0
   print *,'check scatter bamp'
   do iv=1,maxval(Xen%nbf)
    !
    write (*,*) 'start,end',ib,iv
    !
    Xo_scatt%os = (/iv,1,1,i_spinor/)
    call scatter_Bamp_gpu(Xo_scatt)
    !
    !DEV_ACC_DEBUG data present(V_pert,Xo_scatt_rhotw_p,WF_p)
    !DEV_ACC parallel loop collapse(2) private(ig3,iw)
    !DEV_CUF kernel do(2) <<<*,*>>>
    !DEV_OMPGPU target map(present,alloc:V_pert,Xo_scatt_rhotw_p,WF_p)
    !DEV_OMPGPU teams loop collapse(2) private(ig3,iw)
    !DEV_OMP parallel do default(shared), private(ig1,ig2,ig3,iw), collapse(2)
    !
    do ig2=X_cols(1),X_cols(2)
      do ig1=X_rows(1),X_rows(2)
       do iw=1,Xw%n_freqs
        do ig3=1,X%ng
          X_temp(ig1,ig2,iw)=X_temp(ig1,ig2,iw)+1._SP/DL_vol*WF_p(ig1,i_spinor,iv)*V_pert_p(ig3,ig2,iw)*Xo_scatt_rhotw_p(ig3)
        end do
       end do
      end do
    end do
    !
    if (iv==maxval(Xen%nbf)) then
       X_PVPSI(X_rows(1):X_rows(2),X_cols(1):X_cols(2),:,ib) = X_PVPSI(X_rows(1):X_rows(2),X_cols(1):X_cols(2),:,ib)+X_temp(:,:,:)
    end if
    !
    !DEV_OMPGPU end target
    !DEV_ACC_DEBUG end data   
    !
    end do 
  end do
 end do
 !
 !AMBO_FREE(WF_pad)
 YAMBO_FREE(X_temp)
 !
end subroutine

!
! Calculate the updated perturbing potential
! At first iteration, V_pert=bare_qpg (IPA response)
!
subroutine Vpert(X,Xw,X_par,il)
 use pars,          ONLY:SP
 use matrix,        ONLY:PAR_matrix
 use frequency,     ONLY:w_samp 
 use R_lattice,     ONLY:bz_samp,bare_qpg
 use X_m,           ONLY:X_t,X_cols,X_rows,V_pert
 use D_lattice,     ONLY:DL_vol
 !
 !
#include<dev_defs.h>
#include<y_memory.h>
 !
 ! Work Space
 !
 type(PAR_matrix), target :: X_par
 type(X_t)            :: X
 type(w_samp)         :: Xw
 !
 integer  :: ig1,ig2,ig3,iw,il,ib,i_spinor
 !
 V_pert=0
 !
 print *,'started computing V_pert'
 call flush()
 !
 !$DEV_OMP parallel do default(shared), private(ig1,iw)
 do ig1=2,X%ng
  do iw=1,Xw%n_freqs
   V_pert(ig1,ig1,iw)=1._SP/bare_qpg(1,ig1)**2
  enddo
 end do
 !$DEV_OMP end parallel  do
 !
 if (il==1) return
 !
 !$DEV_OMP parallel do default(shared), collapse(2), private(ig1,ig2,ig3,iw)
 do ig2=X_cols(1),X_cols(2)
  do ig1=X_rows(1),X_rows(2)
   do iw=1,Xw%n_freqs
    do ig3=1,X%ng
       V_pert(ig1,ig2,iw)=V_pert(ig1,ig2,iw)+(1._SP/DL_vol)/bare_qpg(1,ig1)**2*X_par%blc(ig1,ig2,iw)
    end do
   end do 
  end do
 end do
 !$DEV_OMP end parallel do

end subroutine
