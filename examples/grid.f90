! Build a grid of rows and columns with the modflow-grid-utils C API from
! Fortran, print each cell's center, and free it.
program grid_example
  use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, &
                                         c_char, c_f_pointer, c_associated
  implicit none

  interface
    integer(c_int) function mgu_grid_structured(column_count, delr, row_count, &
                                                delc, x_origin, y_origin, &
                                                parts, grid) bind(c)
      import :: c_int, c_double, c_ptr
      integer(c_int), value :: column_count, row_count, parts
      real(c_double), intent(in) :: delr(*), delc(*)
      real(c_double), value :: x_origin, y_origin
      type(c_ptr), intent(out) :: grid
    end function mgu_grid_structured
    integer(c_int) function mgu_grid_counts(grid, vertex_count, cell_count, &
                                            corner_count) bind(c)
      import :: c_int, c_ptr
      type(c_ptr), value :: grid
      integer(c_int), intent(out) :: vertex_count, cell_count, corner_count
    end function mgu_grid_counts
    integer(c_int) function mgu_grid_centers(grid, cell_count, center_xy) &
      bind(c)
      import :: c_int, c_double, c_ptr
      type(c_ptr), value :: grid
      integer(c_int), value :: cell_count
      real(c_double), intent(out) :: center_xy(*)
    end function mgu_grid_centers
    subroutine mgu_grid_free(grid) bind(c)
      import :: c_ptr
      type(c_ptr), value :: grid
    end subroutine mgu_grid_free
    type(c_ptr) function mgu_last_error() bind(c)
      import :: c_ptr
    end function mgu_last_error
  end interface

  integer(c_int), parameter :: MGU_OK = 0
  ! DIS column and row widths, in meters; rows are numbered from the top
  real(c_double) :: delr(3) = [100.0d0, 50.0d0, 100.0d0]
  real(c_double) :: delc(2) = [80.0d0, 80.0d0]
  real(c_double), allocatable :: centers(:)
  type(c_ptr) :: grid = c_null_ptr
  integer(c_int) :: vertex_count, cell_count, corner_count
  integer :: cell

  if (mgu_grid_structured(3, delr, 2, delc, 0.0d0, 0.0d0, 1, grid) /= MGU_OK) &
    call fail()
  if (mgu_grid_counts(grid, vertex_count, cell_count, corner_count) /= MGU_OK) &
    call fail()
  ! ask for the count, then pass an array of that size
  allocate (centers(2 * cell_count))
  if (mgu_grid_centers(grid, cell_count, centers) /= MGU_OK) call fail()
  write (*, '(a, i0, a)') 'modflow-grid-utils: ', cell_count, ' cells'
  ! the first cell is the top row's first column
  if (cell_count /= 6 .or. centers(1) /= 100.0d0 / 2 .or. &
      centers(2) /= 120.0d0) then
    write (*, '(a, i0, a, 2g12.5)') 'unexpected: ', cell_count, &
      ' cells, the first at', centers(1), centers(2)
    deallocate (centers)
    call mgu_grid_free(grid)
    stop 1
  end if
  do cell = 1, cell_count
    write (*, '(a, i0, a, 2g12.5)') 'cell ', cell, ':', &
      centers(2 * cell - 1), centers(2 * cell)
  end do
  deallocate (centers)
  call mgu_grid_free(grid)

contains

  ! Print the library's reason for the last error and stop.
  subroutine fail()
    character(kind=c_char), pointer :: text(:)
    integer :: length
    call c_f_pointer(mgu_last_error(), text, [1024])
    length = 0
    do while (text(length + 1) /= char(0))
      length = length + 1
    end do
    write (*, '(a, 1024a)') 'error: ', text(1:length)
    if (allocated(centers)) deallocate (centers)
    if (c_associated(grid)) call mgu_grid_free(grid)
    stop 1
  end subroutine fail

end program grid_example
