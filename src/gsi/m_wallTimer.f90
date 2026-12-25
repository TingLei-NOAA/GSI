module m_wallTimer
!$$$  module documentation block
! module:  m_wallTimer  -- wall-clock multi-timer (MPI_Wtime), extension of m_abstractTimer
!
! abstract: Named wall-clock timers for timermod.  Each timer accumulates the elapsed
!   time between timer_on/timer_ini and timer_off/timer_fnl, and counts the calls.
!   Re-entrant calls of a running timer are counted once (depth counter); an off of a
!   timer that is not running is ignored.  allflush() reduces the timers over all
!   tasks (timer names of the root task) and prints, on root, a table of the total
!   time per timer: min, max and mean over tasks, number of calls, mean time per call
!   and mean percentage of the largest timer, in the style of the OOPS_STATS parallel
!   timing statistics of JEDI.
!
! usage (gsimain):
!   use timermod,    only: timer_typedef, timer_allflush
!   use m_wallTimer, only: wallTimer_typemold
!   call timer_typedef(wallTimer_typemold())   ! before the first timer_ini
!   ...
!   call timer_allflush(6,comm=mpi_comm_world,root=0)
!
! program history log:
!   2026-12-17  lei - initial version (timing comparison with JEDI)
!$$$ end documentation block

  use m_abstractTimer, only: abstractTimer
  use kinds    , only: i_kind, r_double
  implicit none
  private
  public:: timer
  public:: wallTimer_typemold

  integer, parameter:: maxtimers = 256
  integer, parameter:: namelen   = 64

  type, extends(abstractTimer):: timer
    private
    integer:: n = 0
    character(len=namelen):: names(maxtimers)
    real(r_double):: total(maxtimers) = 0._r_double
    real(r_double):: start(maxtimers) = 0._r_double
    integer:: ncalls(maxtimers) = 0
    integer:: depth (maxtimers) = 0
  contains
    procedure, nopass:: mytype
    procedure:: on       => on_
    procedure:: off      => off_
    procedure:: reset    => reset_
    procedure:: flush    => flush_
    procedure:: allflush => allflush_
  end type timer

  type(timer), target, save:: typemold_

  character(len=*), parameter:: myname = 'm_wallTimer'

contains

function wallTimer_typemold() result(mold)
  implicit none
  type(timer), pointer:: mold
  mold => typemold_
end function wallTimer_typemold

function mytype() result(type_)
  implicit none
  character(:), allocatable:: type_
  type_ = '['//myname//'::timer]'
end function mytype

integer function find_(tm, name, add)
  implicit none
  class(timer),     intent(inout):: tm
  character(len=*), intent(in   ):: name
  logical,          intent(in   ):: add
  integer:: i
  do i = 1, tm%n
     if (tm%names(i) == name) then
        find_ = i
        return
     endif
  enddo
  find_ = 0
  if (.not. add .or. tm%n >= maxtimers) return
  tm%n = tm%n + 1
  tm%names (tm%n) = name
  tm%total (tm%n) = 0._r_double
  tm%ncalls(tm%n) = 0
  tm%depth (tm%n) = 0
  find_ = tm%n
end function find_

subroutine on_(tm, name)
  use mpi, only: mpi_wtime
  implicit none
  class(timer),     intent(inout):: tm
  character(len=*), intent(in   ):: name
  integer:: i
  i = find_(tm, name, .true.)
  if (i == 0) return
  if (tm%depth(i) == 0) tm%start(i) = mpi_wtime()
  tm%depth(i) = tm%depth(i) + 1
end subroutine on_

subroutine off_(tm, name)
  use mpi, only: mpi_wtime
  implicit none
  class(timer),     intent(inout):: tm
  character(len=*), intent(in   ):: name
  integer:: i
  i = find_(tm, name, .false.)
  if (i == 0) return
  if (tm%depth(i) == 0) return
  tm%depth(i) = tm%depth(i) - 1
  if (tm%depth(i) == 0) then
     tm%total (i) = tm%total(i) + (mpi_wtime() - tm%start(i))
     tm%ncalls(i) = tm%ncalls(i) + 1
  endif
end subroutine off_

subroutine reset_(tm)
  implicit none
  class(timer), intent(inout):: tm
  tm%n = 0
end subroutine reset_

subroutine flush_(tm, lu)
  implicit none
  class(timer),         intent(in):: tm
  integer(kind=i_kind), intent(in):: lu
  integer:: i
  write(lu,'(a)') 'GSI_TIMERS ---------- local timing statistics (seconds) ----------'
  do i = 1, tm%n
     write(lu,'(a,1x,a,":",f12.3,i9)') 'GSI_TIMERS', tm%names(i), tm%total(i), tm%ncalls(i)
  enddo
end subroutine flush_

subroutine allflush_(tm, lu, comm, root)
  use mpi
  implicit none
  class(timer),         intent(in):: tm
  integer(kind=i_kind), intent(in):: lu
  integer(kind=i_kind), intent(in):: comm
  integer(kind=i_kind), intent(in):: root
  integer:: n, i, j, ierr, myrank, ntasks
  character(len=namelen), allocatable:: names(:)
  real(r_double), allocatable:: loc(:), tmin(:), tmax(:), tsum(:)
  integer, allocatable:: ncal(:)
  real(r_double):: tref, tavg

  call mpi_comm_rank(comm, myrank, ierr)
  call mpi_comm_size(comm, ntasks, ierr)

  ! Timer names of the root task
  n = tm%n
  call mpi_bcast(n, 1, mpi_integer, root, comm, ierr)
  if (n == 0) return
  allocate(names(n), loc(n), tmin(n), tmax(n), tsum(n), ncal(n))
  if (myrank == root) names(1:n) = tm%names(1:n)
  call mpi_bcast(names, n*namelen, mpi_character, root, comm, ierr)

  do i = 1, n
     loc(i) = 0._r_double
     ncal(i) = 0
     do j = 1, tm%n
        if (tm%names(j) == names(i)) then
           loc(i)  = tm%total(j)
           ncal(i) = tm%ncalls(j)
           exit
        endif
     enddo
  enddo
  call mpi_reduce(loc, tmin, n, mpi_double_precision, mpi_min, root, comm, ierr)
  call mpi_reduce(loc, tmax, n, mpi_double_precision, mpi_max, root, comm, ierr)
  call mpi_reduce(loc, tsum, n, mpi_double_precision, mpi_sum, root, comm, ierr)

  if (myrank == root) then
     tref = maxval(tsum) / ntasks
     if (tref <= 0._r_double) tref = 1._r_double
     write(lu,'(a)') ''
     write(lu,'(a,i0,a)') 'GSI_TIMERS ---------------- Parallel Timing Statistics (', ntasks, &
                          ' MPI tasks, seconds) ----------------'
     write(lu,'(a,1x,a40,a12,a12,a12,a9,a12,a8)') 'GSI_TIMERS', 'Name', 'min', 'max', 'avg', &
                          'calls', 'avg/call', '%'
     do i = 1, n
        tavg = tsum(i) / ntasks
        write(lu,'(a,1x,a40,3f12.3,i9,f12.5,f8.2)') 'GSI_TIMERS', names(i), tmin(i), tmax(i), &
             tavg, ncal(i), tavg / max(ncal(i), 1), 100._r_double * tavg / tref
     enddo
     write(lu,'(a)') 'GSI_TIMERS ---------------- End Parallel Timing Statistics ----------------'
     write(lu,'(a)') 'GSI_TIMERS (calls and avg/call from the root task; timers of the root task only)'
  endif
  deallocate(names, loc, tmin, tmax, tsum, ncal)
end subroutine allflush_

end module m_wallTimer
