! Each input row specifies a state, duration, model, two uniforms and one normal.
program heston_exact_transition
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use qf_equity, only: dp
    use qf_heston, only: heston_parameters
    use qf_heston_exact, only: heston_exact_result,heston_exact_step
    implicit none
    type(heston_parameters) :: m
    type(heston_exact_result) :: x
    real(dp) :: spot,dt,carry,u1,u2,z
    integer :: ios
    print '(a)','spot,variance,integrated_variance,terms,status'
    do
        read(*,*,iostat=ios) spot,m%v0,dt,carry,m%kappa,m%theta,m%sigma,m%rho,u1,u2,z
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'Expected spot v dt carry kappa theta sigma rho u_var u_integral z_spot'
        x=heston_exact_step(spot,m%v0,dt,carry,m,u1,u2,z)
        print '(es24.16e3,2(a,es24.16e3),2(a,i0))',x%spot,',',x%variance,',',x%integrated_variance,',',x%terms,',',x%status
    end do
end program
