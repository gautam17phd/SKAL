!> MPI layer. Built with -DSKAL_MPI it uses MPI (OpenMPI, MPICH, Intel MPI); without it, the same
!> calls run serially. Work is distributed cyclically: rank r handles items r+1, r+1+nproc, ...
!> Results are accumulated in zero-initialised arrays and combined with par_sum.
module skal_parallel
#ifdef SKAL_MPI
  use mpi
#endif
  use skal_kinds, only: dp
  implicit none
  private
  public :: par_init, par_finalize, par_rank, par_size, par_root, par_sum_r, par_sum_c, &
            par_mine, par_barrier, par_wtime

  integer :: my_rank = 0, n_ranks = 1

contains

  subroutine par_init()
#ifdef SKAL_MPI
    integer :: ierr
    call mpi_init(ierr)
    call mpi_comm_rank(MPI_COMM_WORLD, my_rank, ierr)
    call mpi_comm_size(MPI_COMM_WORLD, n_ranks, ierr)
#endif
  end subroutine par_init

  subroutine par_finalize()
#ifdef SKAL_MPI
    integer :: ierr
    call mpi_finalize(ierr)
#endif
  end subroutine par_finalize

  subroutine par_barrier()
#ifdef SKAL_MPI
    integer :: ierr
    call mpi_barrier(MPI_COMM_WORLD, ierr)
#endif
  end subroutine par_barrier

  integer function par_rank()
    par_rank = my_rank
  end function par_rank

  integer function par_size()
    par_size = n_ranks
  end function par_size

  logical function par_root()
    par_root = (my_rank == 0)
  end function par_root

  !> .true. if work item i (1-based) belongs to this rank (cyclic distribution)
  logical function par_mine(i)
    integer, intent(in) :: i
    par_mine = (mod(i - 1, n_ranks) == my_rank)
  end function par_mine

  real(dp) function par_wtime()
#ifdef SKAL_MPI
    par_wtime = mpi_wtime()
#else
    integer(8) :: c, r
    call system_clock(c, r)
    par_wtime = real(c, dp) / real(r, dp)
#endif
  end function par_wtime

  !> In-place sum over all ranks of n real values (any array, passed by sequence association)
  subroutine par_sum_r(a, n)
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n)
#ifdef SKAL_MPI
    integer :: ierr
    call mpi_allreduce(MPI_IN_PLACE, a, n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
  end subroutine par_sum_r

  subroutine par_sum_c(a, n)
    integer, intent(in) :: n
    complex(dp), intent(inout) :: a(n)
#ifdef SKAL_MPI
    integer :: ierr
    call mpi_allreduce(MPI_IN_PLACE, a, n, MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
  end subroutine par_sum_c

end module skal_parallel
