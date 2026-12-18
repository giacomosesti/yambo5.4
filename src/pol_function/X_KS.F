! License-Identifier: GPL
!
! Copyright (C) 2013 The Yambo Team
!
! Authors (see AUTHORS file for details): GS
!
!
! Solve St equation with perturbation XPVPSI
!
subroutine X_KS(X,Xw,Xen,WF_G)
 use pars,          ONLY:SP 
 use wave_func,     ONLY:WAVEs
 use matrix,        ONLY:PAR_matrix
 use electrons,     ONLY:levels,n_sp_pol
 use frequency,     ONLY:w_samp
 use R_lattice,     ONLY:qindx_X,bz_samp,G_m_G,bare_qpg
 use D_lattice,     ONLY:DL_vol
 use collision_el,  ONLY:elemental_collision 
 use X_m,           ONLY:X_t,X_cols,X_rows,X_PVPSI,V_pert
 use hamiltonian    ONLY:Hzero_G,DEV_VAR(Hzero_G)
 !
#include<dev_defs.h>
#include<y_memory.h>
 !
 ! Work Space
 !
 type(levels)         :: Xen 
 type(X_t)            :: X
 type(w_samp)         :: Xw
 type(WAVEs)          :: WF_G
 !
 integer      :: ig1,ig2,ig3,iw,il,ib,i_spinor,iv,isc
 complex(SP)  :: tmp,val
 real(SP),parameter :: alpha=1.02_SP
 real(SP)     :: psi2(maxval(Xen%nbf)),acc_norm,Ham(:,:)
 type(elemental_collision), target :: Xo_scatt
 !
 !
 ! projector check
 !
 !do ib=1,2
 ! do iv=1,maxval(Xen%nbf)
 !   do ig2=1,8
 !    do i_spinor=1,n_sp_pol
 !     val=(0._SP,0._SP)
 !     acc_norm=0._SP
 !     !DEV_OMP parallel do default(shared) private(ig1) reduction(+:val,acc_norm)
 !     do ig1=X_rows(1),X_rows(2)
 !         val=val+conjg(WF_G%c(ig1,i_spinor,iv))*X_PVPSI(ig1,ig2,1,i_spinor,ib)
 !         acc_norm=acc_norm+abs(WF_G%c(ig1,i_spinor,iv))**2
 !     end do
 !     !   
 !     psi2(iv) = acc_norm
 !     write(65,*) ib,iv,i_spinor,ig2,abs(val)
 !     write(66,*) ib,iv,i_spinor,ig2,abs(val)/sqrt(sum(abs(X_PVPSI(:,ig2,1,i_spinor,ib))**2,dim=1))
 !    end do
 !   end do
 !   if (ib==1) then
 !    write(67,*) iv,sqrt(psi2(iv))      
 !    write(68,*) iv,sqrt(sum(abs(WF_G%c(:,1,iv))**2,dim=1)) 
 !    if (iv>ib) write(67,*) iv,ib,abs(sum(conjg(WF_G%c(:,1,ib)*WF_G%c(:,1,iv)),dim=1))
 !   end if
 ! end do
 !end do
 !stop 'testing'
 !
 ! Build KS hamiltonian in G space
 !
 if ( .not. allocated(Hzero_G)) then
   YAMBO_ALLOC(Hzero_G,(X%ng,X%ng,n_sp_pol))
 else if  (size(Hzero_G) .ne. (X%ng*X%ng*n_sp_pol)) then 
   YAMBO_FREE(Hzero_G)
   YAMBO_ALLOC(Hzero_G,(X%ng,X%ng,n_sp_pol))
 end if        
 !
 do ig2=X_cols(1),X_cols(2)
  do ig1=X_rows(1),X_rows(2)
    
  end do
 end do 
#ifdef _GPU
 YAMBO_ALLOC_GPU_SOURCE(DEV_VAR(Hzero_G),Hzero_G)
#endif
 !
 !
 ! Loop to solve St.
 ! We have to solve twice for each frequency, as both \Deltac^(+)+ and \Deltac^(-) are needed to determine the density
 ! (H-E_m\pm w) \Deltac^(\pm) = X_PVPSI(G,G',w,is,ib)
 !
 !
 do ib=X%ib(1),X%ib(2)
  do i_spinor=1,n_sp_pol
   do iw=1,Xw%n_freqs
    do ig2=X_cols(1),X_cols(2)
      !
      do j=0,1
      !
      ! ansatz, built through the projector as
      ! 
      ! \Deltac_{G,G',w,is,ib}=X_PVPSI(G,G',w,is,ib)/(|G|^2/2-E_m \pm w +\alpha)
      !
      do ig1=X_rows(1),X_rows(2)
         X_PVPSI(ig1,ig2,iw,is,ib)=X_PVPSI(ig1,ig2,iw,is,ib)/(bare_qpg(1,ig)**2/2._SP-Xen%E(ib,1,i_spinor)+(2*j-1)*(Xw%er(iw)+cI*Xw%dr(iw))+alpha)
      end do
      !
      ! Build KS 


    end do
   end do 
  end do
 end do 
 !
 !
#ifdef _GPU
 YAMBO_FREE_GPU(DEV_VAR(Hzero_G))
#endif
 !
end subroutine
 !


subroutine X_K(X,Xw,Xen,WF_G)
 use pars,          ONLY:SP
 use wave_func,     ONLY:WAVEs
 use matrix,        ONLY:PAR_matrix
 use electrons,     ONLY:levels,n_sp_pol
 use frequency,     ONLY:w_samp
 use R_lattice,     ONLY:qindx_X,bz_samp,G_m_G,bare_qpg
 use D_lattice,     ONLY:DL_vol
 use collision_el,  ONLY:elemental_collision
 use X_m,           ONLY:X_t,X_cols,X_rows,X_PVPSI,V_pert
 use hamiltonian    ONLY:Hzero_G,DEV_VAR(Hzero_G)
 !
#include<dev_defs.h>
#include<y_memory.h>
 !
 ! Work Space
 !
 type(levels)         :: Xen
 type(X_t)            :: X
 type(w_samp)         :: Xw
 type(WAVEs)          :: WF_G
 !
 integer      :: ig1,ig2,ig3,iw,il,ib,i_spinor,iv,isc
 complex(SP)  :: tmp,val
 real(SP),parameter :: alpha=1.02_SP
 real(SP)     :: psi2(maxval(Xen%nbf)),acc_norm,Ham(:,:)
 type(elemental_collision), target :: Xo_scatt



