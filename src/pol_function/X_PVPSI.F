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
 use R_lattice,     ONLY:qindx_X,bz_samp,G_m_G,G_m_G_d
 use D_lattice,     ONLY:DL_vol
 use collision_el,  ONLY:elemental_collision 
 use X_m,           ONLY:X_t,X_cols,X_rows,X_PVPSI,V_pert
 use gpu_m,         ONLY:have_gpu 
 use devxlib,       ONLY:devxlib_memcpy_d2h,devxlib_memset_d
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
 integer      :: ig1,ig2,ig3,ig_temp,iw,il,ib,i_spinor,iv,isc,ng_GmG
 complex(SP)  :: tmp
 type(elemental_collision), target :: Xo_scatt
 !
 complex(SP), allocatable           :: WF_p(:,:,:)
 complex(SP), allocatable DEV_ATTR  :: WF_p_d(:,:,:)
 complex(SP), pointer DEV_ATTR      :: Xo_scatt_rhotw_p(:)
 complex(SP), allocatable DEV_ATTR  :: V_pert_d(:,:,:)
 complex(SP), allocatable           :: X_temp(:,:,:)
 complex(SP), allocatable DEV_ATTR  :: X_temp_d(:,:,:) 
 !
 Xo_scatt_rhotw_p => DEV_VAR(Xo_scatt%rhotw)
 !
 X_PVPSI=0
 YAMBO_ALLOC(X_temp,(X_rows(1):X_rows(2),X_cols(1):X_cols(2),1:Xw%n_freqs))
#ifdef _GPU 
 YAMBO_ALLOC_GPU(X_temp_d,(X_rows(1):X_rows(2),X_cols(1):X_cols(2),1:Xw%n_freqs))
 YAMBO_ALLOC_GPU_SOURCE(DEV_VAR(V_pert),V_pert)
#endif
 !
 ng_GmG = maxval(G_m_G)  
#ifdef _GPU
  YAMBO_FREE_GPU(DEV_VAR(G_m_G))
  YAMBO_ALLOC_GPU_SOURCE(DEV_VAR(G_m_G),G_m_G)
#endif
 !
 YAMBO_ALLOC(WF_p,(min(wf_ng+1,ng_GmG),n_sp_pol,maxval(Xen%nbf)))
 WF_p = (0._SP,0._SP)
 WF_p(1:min(wf_ng,ng_GmG),:,:) = WF%c(1:min(wf_ng,ng_GmG),:,:)
#ifdef _GPU
 YAMBO_ALLOC_GPU_SOURCE(DEV_VAR(WF_p),WF_p)
#endif
 !
 do ib=1,X%ib(2)-X%ib(1)+1
  do i_spinor=1,n_sp_pol
   !
   ! first term (from delta function) is summed with a 1/N_v factor
   ! second term (Projector on all valence bands) is summed over all valence bands
   !
   ! no metallic case at the moment (to be developed, maybe)
   !
   Xo_scatt%is = (/ib,1,1,i_spinor/)
   Xo_scatt%qs = (/1,1,1/)
   X_temp=0._SP
   if (have_gpu) call devxlib_memset_d(DEV_VAR(X_temp),val=(0._SP,0._SP))
   !
   print *,'check scatter bamp'
   do iv=1,maxval(Xen%nbf)
    !
    Xo_scatt%os = (/iv,1,1,i_spinor/)
    call scatter_Bamp_gpu(Xo_scatt)
    !
    !DEV_ACC_DEBUG data present(V_pert,Xo_scatt_rhotw_p,WF_p)
    !DEV_ACC parallel loop collapse(3) private(ig3,ig_temp)
    !DEV_CUF kernel do(3) <<<*,*>>>
    !DEV_OMPGPU target map(present,alloc:V_pert,Xo_scatt_rhotw_p,WF_p)
    !DEV_OMPGPU teams loop collapse(3) private(ig3,ig_temp)
    !DEV_OMP parallel do default(shared), private(ig1,ig2,ig3,ig_temp,iw), collapse(3)
    !
    do iw=1,Xw%n_freqs
     do ig2=X_cols(1),X_cols(2)
      do ig1=X_rows(1),X_rows(2)
        tmp=0
        do ig3=1,X%ng
          ig_temp=G_m_G(ig1,ig3)
          tmp=tmp-1._SP/DL_vol/maxval(Xen%nbf)*DEV_VAR(WF_p)(min(ig_temp,wf_ng+1),i_spinor,ib)* &
&             DEV_VAR(V_pert)(ig3,ig2,iw) +1._SP/DL_vol*DEV_VAR(WF_p)(ig1,i_spinor,iv)*         &
&             DEV_VAR(V_pert)(ig3,ig2,iw)*Xo_scatt_rhotw_p(ig3)
        end do
        X_temp(ig1,ig2,iw)=tmp
       end do
      end do
    end do
    !
    !DEV_OMPGPU end target
    !DEV_ACC_DEBUG end data   
    !
    if (have_gpu) call devxlib_memcpy_d2h(X_temp,DEV_VAR(X_temp))
    X_PVPSI(X_rows(1):X_rows(2),X_cols(1):X_cols(2),:,i_spinor,ib) = &
&           X_PVPSI(X_rows(1):X_rows(2),X_cols(1):X_cols(2),:,i_spinor,ib)+X_temp(:,:,:)
    !
    end do 
  end do
 end do
 !
 YAMBO_FREE(X_temp) 
 YAMBO_FREE(WF_p)
#ifdef _GPU
 YAMBO_FREE_GPU(DEV_VAR(X_temp))
 YAMBO_FREE_GPU(DEV_VAR(WF_p))
 YAMBO_FREE_GPU(DEV_VAR(V_pert))
#endif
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
 !$DEV_OMP parallel do default(shared), collapse(2), private(ig1,ig2,iw)
 do ig2=X_cols(1),X_cols(2)
  do ig1=X_rows(1),X_rows(2)
   do iw=1,Xw%n_freqs
       V_pert(ig1,ig2,iw)=V_pert(ig1,ig2,iw)+(1._SP/DL_vol)/bare_qpg(1,ig1)**2*X_par%blc(ig1,ig2,iw)
   end do 
  end do
 end do
 !$DEV_OMP end parallel do

end subroutine
