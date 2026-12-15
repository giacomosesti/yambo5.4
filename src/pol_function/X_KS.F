! License-Identifier: GPL
!
! Copyright (C) 2013 The Yambo Team
!
! Authors (see AUTHORS file for details): GS
!
!
! Solve St equation with perturbation XPVPSI
!
subroutine X_KS(X,Xw,Xen)
 use pars,          ONLY:SP 
 use wave_func,     ONLY:WF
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
 integer      :: ig1,ig2,ig3,iw,il,ib,i_spinor,iv,isc
 complex(SP)  :: tmp,val
 type(elemental_collision), target :: Xo_scatt
 !
 !
 do ib=1,X%ib(2)-X%ib(1)+1
  do ig2=X_cols(1),X_cols(2)
   do iv=1,maxval(Xen%nbf)
    do i_spinor=1,n_sp_pol
      val=0._SP
      do ig1=X_rows(1),X_rows(2)
          val=val+conjg(WF%c(ig1,i_spinor,iv))*X_PVPSI(ig1,ig2,1,i_spinor,ib)
      end do
      write(65,*) ib,iv,i_spinor,ig2,real(val),aimag(val)
    end do
   end do
  end do
 end do
 stop 'testing'

end subroutine
