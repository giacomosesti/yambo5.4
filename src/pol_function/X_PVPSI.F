! License-Identifier: GPL
!
! Copyright (C) 2013 The Yambo Team
!
! Authors (see AUTHORS file for details): GS
!
function X_PVPSI(Vpert,Dip)
 use wave_func,     ONLY:WF
 use R_lattice,     ONLY:qindx_X,bz_samp,G_m_G
 !
 ! Work Space
 !
 integer  :: ig1,ig2,ig3,iw,il,ib,i_spinor,iv,isc
 type(elemental_collision), target :: Xo_scatt
 complex(SP), pointer DEV_ATTR :: Xo_rhotw_p(:)
 !
 call elemental_collision_alloc(isc,NG=isc%ngrho,GAMP_NG=(/X%ng,X%ng/),TITLE="X")
 isc_gamp_p   => DEV_VAR(isc%gamp)
 isc_rhotw_p  => DEV_VAR(isc%rhotw)
 isc%qs(2:)=(/q%sstar(iqbz,1),q%sstar(iqbz,1)/)
 call scatter_Gamp_gpu(isc,'c')
 !
 !$DEV_OMP parallel do default(shared), private(ig1,ig2,ig3,i_spinor,ib,iw,Xo,Xo_rhotw_p)
 do ib=1,X%nb
  do i_spinor=1,2     
   Xo_scatt%is = (/ib,1,1,i_spinor/)
   Xo_scatt%qs=(/1,1,1/)
   do iw=1,Xw%n_freqs
    do ig1=1,X%ng
     do ig2=1,X%ng
      !
      ! first term (from delta function)
      !
      do ig3=1,X%ng
       X_PVPSI(ig1,ig2,iw,:)=X_PVPSI(ig1,ig2,iw,:)-sqrt(DL_vol/4._DP*pi)*WF%c(G_m_G(ig1,ig3),i_spinor,:)*V_pert(ig3,ig2)
      end do
      !
      ! second term (Projector on all valence bands)
      ! how with metallic bands? (unclear at the moment)
      !
      do iv=1,Xen%nbf
       !
       Xo_scatt%os = (/iv,1,1,i_spin/)
       call scatter_Bamp_gpu(Xo_scatt)
       !   
       do ig3=1,X%ng
        X_PVPSI(ig1,ig2,iw,ib)=X_PVPSI(ig1,ig2,iw,:)-sqrt(DL_vol/4._DP*pi)*WF%c(ig1,i_spinor,iv)*V_pert(ig3,ig2)*Xo_scatt_rhotw_p(ig3)
       end do
      end do
      !
     end do
    end do 
   end do
  end do 
 end do








end function


function V_pert(X,Psi_par,il)
 use wave_func,     ONLY:WF
 use R_lattice,     ONLY:bz_samp,G_m_G,bare_qpg
 !
 ! Work Space
 !
 integer  :: ig1,ig2,ig3,iw,il,ib,i_spinor
 !
 !
 !$DEV_OMP parallel do default(shared), private(ig1,iw)
 do iw=1,Xw%n_freqs
  do ig1=1,X%ng
   V_pert(ig1,ig1,iw)=(4._DP*pi/DL_vol)/bare_qpg(1,ig1)**2
  enddo
 end do
 !$DEV_OMP end parallel  do
 !
 if il==1 goto 100
 !
 !$DEV_OMP parallel do default(shared), private(ig1,ig2,ig3,ib,iw,i_spinor)
 do iw=1,Xw%n_freqs
  do ig1=1,X%ng
   do ig2=1,X%ng
    do ig3=1,X%ng
     do ib=1,X%nb 
      do i_spinor=1,2
       V_pert(ig1,ig2,iw)=V_pert(ig1,ig2,iw)+(4._DP*pi/DL_vol)/bare_qpg(1,ig1)**2* &
&        (conjg(WF%c(G_m_G(ig3,ig1),i_spinor,ib))*Psi_par(ig3,ig2,ib,iw)+conjg(WF%c(G_m_G(ig3,ig1),i_spinor,ib))*Psi_par(ig3,ig2,ib,Nw+iw))
      end do
     end do 
   end do
  end do
 end do
 !$DEV_OMP end parallel do

100 end function
