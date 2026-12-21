!> Module for creating an RTree of elements and searching in this tree
module mod_element_rtree
use iso_c_binding
use data_structure
use mpi
implicit none
public populate_element_rtree, nearby_elements, elements_containing_point, rtree_initialized, tree_slices

logical :: rtree_initialized = .false.
integer, parameter :: tree_slices = n_plane
integer, parameter :: n_phi_slabs = 128 !< Boxes per element and period in the 3D tree

#if STELLARATOR_MODEL
integer, parameter :: ND = 3
#else
integer, parameter :: ND = 2
#endif

interface
  subroutine RZ_minmax(node_list, element_list, i_elm, Rmin, Rmax, Zmin, Zmax, i_plane_query_in)
    use data_structure, only: type_node_list, type_element_list
    implicit none
    type(type_node_list), intent(in)    :: node_list
    type(type_element_list), intent(in) :: element_list
    integer, intent(in)                 :: i_elm
    real*8 , intent(out)                :: Rmin, Rmax, Zmin, Zmax
    integer, intent(in), optional       :: i_plane_query_in
  end subroutine RZ_minmax
  subroutine RZP_minmax(node_list, element_list, i_elm, phi, Rmin, Rmax, Zmin, Zmax)
    use data_structure, only: type_node_list, type_element_list
    implicit none
    type(type_node_list), intent(in)    :: node_list
    type(type_element_list), intent(in) :: element_list
    integer, intent(in)                 :: i_elm
    real*8 , intent(in)                 :: phi
    real*8 , intent(out)                :: Rmin, Rmax, Zmin, Zmax
  end subroutine RZP_minmax
  !> Name is element_rtree to match filename `element_rtree.cpp`.
  !> `void PopulateTree(int n_elms, int *sizes, double **min, double **max)
  subroutine element_rtree(n_elms, sizes, min, max) bind(C, name="PopulateTree")
    import :: C_INT, C_PTR
    integer(C_INT), value, intent(in) :: n_elms
    integer(C_INT), intent(in), dimension(*) :: sizes
    type(C_PTR), intent(in), dimension(*) :: min
    type(C_PTR), intent(in), dimension(*) :: max
  end subroutine element_rtree
  !> `int NumElementsInRect(double minx, double miny, double maxx, double maxy)`
  function num_elements_in_rect(min, max) bind(C,name='NumElementsInRect')
    import C_DOUBLE, C_INT
    real(C_DOUBLE), intent(in), dimension(*)         :: min, max
    integer(C_INT) :: num_elements_in_rect
  end function num_elements_in_rect
  !> `int ElementsInRect(double minx, double miny, double maxx, double maxy, int *ielm)`
  function elements_in_rect(min, max, ielm) bind(C,name='ElementsInRect')
    import C_DOUBLE, C_INT
    real(C_DOUBLE), intent(in), dimension(*)          :: min, max
    integer(C_INT), intent(inout), dimension(*) :: ielm
    integer(C_INT) :: elements_in_rect
  end function elements_in_rect
end interface
type :: type_box_container
   real(C_DOUBLE), allocatable :: min_vals(:) ! Size: n_slices * 3
   real(C_DOUBLE), allocatable :: max_vals(:) ! Size: n_slices * 3
end type type_box_container

contains


subroutine populate_element_rtree(node_list, element_list, use_3D_rtree)
   use iso_c_binding
   use constants, only: PI
   use data_structure, only: type_node_list, type_element_list
   implicit none

  type(type_node_list),    intent(in) :: node_list
  type(type_element_list), intent(in) :: element_list
  logical, intent(in), optional       :: use_3D_rtree
  logical :: use_3D

! Determine whether to use 3D RTree based on argument or compilation flag
#if !STELLARATOR_MODEL
   use_3D = .false.
#else
   if (present(use_3D_rtree)) then
      use_3D = use_3D_rtree
   else
      use_3D = .true.
   end if
#endif

   if (use_3D) then
      call populate_element_rtree_3D(node_list, element_list)
   else
      call populate_element_rtree_2D(node_list, element_list)
   end if
  ! This is just a dispatcher to the appropriate version (2D or 3D) based on compilation flags.
end subroutine populate_element_rtree

!> Populate the RTree with the squares containing elements
!> x=R, y=Z
!>
!> Only one call to this routine can be made simultaneously! It uses a static
!> data structure under the hood.
subroutine populate_element_rtree_2D(node_list, element_list)
    use iso_c_binding
    use constants, only: PI
    use mpi
    
    type(type_node_list),    intent(in) :: node_list
    type(type_element_list), intent(in) :: element_list

    ! --- C Interface Variables ---
    integer(C_INT) :: n_elms_c
    integer(C_INT), allocatable, target :: sizes_c(:)
    type(C_PTR),    allocatable, target :: min_ptrs(:), max_ptrs(:)
    
    ! --- Data Container ---
    ! Must be target so C_LOC can point to its components
    type(type_box_container), allocatable, target :: element_data(:)

    ! --- Local Variables ---
    logical :: is_init
    integer :: i, n, my_id, ierr
    real*8  :: rmin, rmax, zmin, zmax

    n = element_list%n_elements
    n_elms_c = int(n, C_INT)

    ! 1. Allocate Top-Level Arrays
    allocate(sizes_c(n))
    allocate(min_ptrs(n))
    allocate(max_ptrs(n))
    allocate(element_data(n))
    
    call MPI_Initialized(is_init, ierr)

    if (is_init) then
      call MPI_COMM_RANK(MPI_COMM_WORLD, my_id, ierr)
    else
      my_id = 0
    endif

    if (my_id .eq. 0) then
      write(*,*) "Initializing 2D RTree (Axisymmetric)..."
    endif

    ! 2. Loop over elements
    do i = 1, n
       
       ! Calculate R/Z extents using standard JOREK routine (axisymmetric)
       call RZ_minmax(node_list, element_list, i, rmin, rmax, zmin, zmax)

       ! In 2D, we have exactly 1 box per element
       sizes_c(i) = 1

       allocate(element_data(i)%min_vals(ND))
       allocate(element_data(i)%max_vals(ND))

       ! 3. Define the Box
       ! R and Z come from the element geometry
       element_data(i)%min_vals(1) = real(rmin, C_DOUBLE)
       element_data(i)%min_vals(2) = real(zmin, C_DOUBLE)
       
       element_data(i)%max_vals(1) = real(rmax, C_DOUBLE)
       element_data(i)%max_vals(2) = real(zmax, C_DOUBLE)

#if STELLARATOR_MODEL
       ! Initialise phi component for stellarator geometry.
       element_data(i)%min_vals(3) = real(0, C_DOUBLE)
       element_data(i)%max_vals(3) = real(2.*PI, C_DOUBLE)
#endif

       ! 4. Store Pointers for C++
       min_ptrs(i) = C_LOC(element_data(i)%min_vals)
       max_ptrs(i) = C_LOC(element_data(i)%max_vals)

    end do

    ! 5. Call C++
    call element_rtree(n_elms_c, sizes_c, min_ptrs, max_ptrs)

    rtree_initialized = .true.

  end subroutine populate_element_rtree_2D

!> Populate the RTree with boxes in (R, Z, phi): each element gets n_phi_slabs boxes per period of
!> the grid geometry.
!>
!> A box holds the element over its whole slab [phi_j, phi_j + dphi]: for fixed (s,t), linear
!> interpolation in phi between the two end planes is off by at most max|d2R/dphi2| * dphi**2 / 8.
!> The union of the exact R,Z extents at the two end planes (RZP_minmax), enlarged by this pad,
!> therefore contains the element. max|d2R/dphi2| is bounded by
!>   sum_k mode_coord(k)**2 * sum_{vertex,dof} |x(k,dof) * size| * max|basis function|.
!> No search for extrema in phi is needed, so no extremum can be missed.
!>
!> Only one call to this routine can be made simultaneously! It uses a static
subroutine populate_element_rtree_3D(node_list, element_list)
  use iso_c_binding
  use constants, only: PI
  use phys_module, only: mode_coord
  use mod_basisfunctions, only: basisfunctions
  use mpi

  type(type_node_list),    intent(in) :: node_list
  type(type_element_list), intent(in) :: element_list

  ! Variables for the C Interface
  integer(C_INT) :: n_elms_c
  integer(C_INT), allocatable, target :: sizes_c(:)
  type(C_PTR),    allocatable, target :: min_ptrs(:), max_ptrs(:)
  
  ! Storage for the actual data (Jagged arrays)
  type(type_box_container), allocatable, target :: element_data(:)

  ! Local logic variables
  integer :: i, j, k, iv, kf, i_node, n, num_boxes, my_id, ierr
  real*8 :: rmin, rmax, zmin, zmax, rmin_next, rmax_next, zmin_next, zmax_next
  real*8 :: phi_start, phi_end, period, dphi
  real*8 :: G(n_vertex_max,n_degrees), G_max(n_vertex_max,n_degrees)
  real*8 :: coef_bound(2), d2_bound(2), pad(2)   ! (R, Z)
  integer :: idx
  logical :: is_init

  integer, parameter :: n_sample  = 60        ! samples per direction for the maximum of the basis functions
  real*8,  parameter :: box_slack = 1.d-10    ! [m] round-off between RZP_minmax and interp_RZP
  real*8,  parameter :: phi_slack = 1.d-9     ! [rad] round-off of phi at 0 and at the period

  period = 2.d0 * PI / real(n_coord_period, 8)

  ! Maximum of |basis function| on the element (sampled, 2 % margin)
  G_max = 0.d0
  do i = 0, n_sample
    do j = 0, n_sample
      call basisfunctions(real(i,8)/real(n_sample,8), real(j,8)/real(n_sample,8), G)
      G_max = max(G_max, abs(G))
    end do
  end do
  G_max = 1.02d0 * G_max

  n = element_list%n_elements
  n_elms_c = int(n, C_INT)

  ! Allocate arrays for the C interface
  allocate(sizes_c(n))
  allocate(min_ptrs(n))
  allocate(max_ptrs(n))
  
  ! Allocate the container that holds the jagged actual data
  allocate(element_data(n))

  call MPI_Initialized(is_init, ierr)

  if (is_init) then
    call MPI_COMM_RANK(MPI_COMM_WORLD, my_id, ierr)
  else
    my_id = 0
  endif

  if (my_id .eq. 0) then
     write(*,*) "Generating RTree phi slabs..."
  endif

  ! Loop over all elements
  !$omp parallel do default(shared) &
  !$omp private(i, j, k, iv, kf, i_node, num_boxes, rmin, rmax, zmin, zmax) &
  !$omp private(rmin_next, rmax_next, zmin_next, zmax_next, phi_start, phi_end, idx) &
  !$omp private(coef_bound, d2_bound, pad, dphi) &
  !$omp schedule(dynamic)
  do i = 1, n
      ! -----------------------------------------------------------------------
      ! STEP 1: Bound of |d2R/dphi2|, |d2Z/dphi2| on this element -> pad of the boxes
      ! -----------------------------------------------------------------------
      d2_bound = 0.d0
      do k = 2, n_coord_tor
        coef_bound = 0.d0
        do iv = 1, n_vertex_max
          i_node = element_list%element(i)%vertex(iv)
          do kf = 1, n_degrees
            coef_bound = coef_bound + abs(node_list%node(i_node)%x(k,kf,1:2) * element_list%element(i)%size(iv,kf)) * G_max(iv,kf)
          end do
        end do
        d2_bound = d2_bound + real(mode_coord(k),8)**2 * coef_bound
      end do

      ! An element that does not depend on phi needs one box only
      num_boxes = n_phi_slabs
      if (all(d2_bound .eq. 0.d0)) num_boxes = 1

      dphi = period / real(num_boxes, 8)
      pad  = d2_bound * dphi**2 / 8.d0 + box_slack

      ! Store size for C interface
      sizes_c(i) = int(num_boxes, C_INT)
      
      ! Allocate memory for this specific element (ND = 3: R, Z, Phi)
      allocate(element_data(i)%min_vals(num_boxes * ND))
      allocate(element_data(i)%max_vals(num_boxes * ND))

      ! -----------------------------------------------------------------------
      ! STEP 2: Calculate Bounding Boxes of the phi slabs
      ! -----------------------------------------------------------------------

      ! Pre-calculate initial plane Min/Max R/Z
      phi_start = 0.d0
      call RZP_minmax(node_list, element_list, i, phi_start, &
                                rmin, rmax, zmin, zmax)

      do j = 1, num_boxes
          phi_start = real(j-1, 8) * dphi
          phi_end   = real(j, 8) * dphi
          if (j .eq. num_boxes) phi_end = period

          ! Calculate R/Z min/max at the NEXT plane
          call RZP_minmax(node_list, element_list, i, phi_end, &
                                    rmin_next, rmax_next, zmin_next, zmax_next)

          ! The first and the last box take the round-off of phi at 0 and at the period
          if (j .eq. 1)         phi_start = - phi_slack
          if (j .eq. num_boxes) phi_end   = period + phi_slack

          idx = (j - 1) * ND

          ! Min Coordinate (R, Z, Phi): extent at both ends of the slab, enlarged by the pad
          element_data(i)%min_vals(idx + 1) = real(min(rmin, rmin_next) - pad(1), C_DOUBLE)
          element_data(i)%min_vals(idx + 2) = real(min(zmin, zmin_next) - pad(2), C_DOUBLE)
          element_data(i)%min_vals(idx + 3) = real(phi_start, C_DOUBLE)

          ! Max Coordinate (R, Z, Phi)
          element_data(i)%max_vals(idx + 1) = real(max(rmax, rmax_next) + pad(1), C_DOUBLE)
          element_data(i)%max_vals(idx + 2) = real(max(zmax, zmax_next) + pad(2), C_DOUBLE)
          element_data(i)%max_vals(idx + 3) = real(phi_end, C_DOUBLE)

          ! Move next to current for the next iteration
          rmin = rmin_next; rmax = rmax_next
          zmin = zmin_next; zmax = zmax_next
      end do

      ! -----------------------------------------------------------------------
      ! STEP 3: Assign C Pointers
      ! -----------------------------------------------------------------------
      ! We get the address of the first element of the allocated arrays
      min_ptrs(i) = C_LOC(element_data(i)%min_vals)
      max_ptrs(i) = C_LOC(element_data(i)%max_vals)

  end do
  !$omp end parallel do
  
   !   do i = 1, n
   !    num_boxes = sizes_c(i)
   !       write(*,*) 'boxes for element ', i, ' : ', num_boxes
   !       do j = 1, num_boxes
   !          idx = (j - 1) * ND 
   !          write(*,*) 'Box ', j, ': Rmin=', element_data(i)%min_vals(idx + 1), &
   !                      ' Rmax=', element_data(i)%max_vals(idx + 1), &
   !                      ' Zmin=', element_data(i)%min_vals(idx + 2), &
   !                      ' Zmax=', element_data(i)%max_vals(idx + 2), &
   !                      ' Phimin=', element_data(i)%min_vals(idx + 3), &
   !                      ' Phimax=', element_data(i)%max_vals(idx + 3)
   !       end do
   !    end do

  if (my_id .eq. 0) then
    write(*,*) "Populating C++ RTree..."
  endif
  
  ! Call the C function
  call element_rtree(n_elms_c, sizes_c, min_ptrs, max_ptrs)

  ! Cleanup (Assuming C++ copied the data, which ElementTree.Insert usually does)
  rtree_initialized = .true.

end subroutine populate_element_rtree_3D

!> Find probable neighbours of element i and return their indices.
!> This is done by taking the bounding box of an element and expanding
!> it slightly (10^-6 in absolute value) and returning all elements in
!> this box, except element i
subroutine nearby_elements(node_list, element_list, i_elm, i_nearby)
  use constants, only: PI
  type(type_node_list), intent(in)    :: node_list
  type(type_element_list), intent(in) :: element_list
  integer, intent(in)                 :: i_elm
  integer, dimension(:), allocatable, intent(out) :: i_nearby
  integer(C_int), dimension(:), allocatable       :: i_nearby_C

  real*8, dimension(n_vertex_max, 2) :: vertices
  real(C_DOUBLE), dimension(ND) :: min_bb, max_bb
  integer(C_INT) :: num_elements
  integer :: iv

  do iv=1,n_vertex_max
     vertices(iv,:) = get_vertex_pos_in_rtree_plane(node_list%node(element_list%element(i_elm)%vertex(iv))%x(1:n_coord_tor,1,1:2))
  enddo

  min_bb (1) = real(minval(vertices(:,1)) - 1d-6, kind=C_DOUBLE)
  max_bb (1) = real(maxval(vertices(:,1)) + 1d-6, kind=C_DOUBLE)

  min_bb (2) = real(minval(vertices(:,2)) - 1d-6, kind=C_DOUBLE)
  max_bb (2) = real(maxval(vertices(:,2)) + 1d-6, kind=C_DOUBLE)

#if STELLARATOR_MODEL
  min_bb (3) = real(0.d0, kind=C_DOUBLE)
  max_bb (3) = real(0.d0, kind=C_DOUBLE)
#endif

  num_elements = int(num_elements_in_rect(min_bb, max_bb))
  allocate(i_nearby(num_elements),i_nearby_C(num_elements))
  num_elements = int(elements_in_rect(min_bb, max_bb, i_nearby_C))
  i_nearby = int(i_nearby_C(1:num_elements))
end subroutine nearby_elements

!> Find elements that could probably contain this point.
subroutine elements_containing_point(R, Z, phi, i_elms)
  real*8, intent(in)                              :: R, Z, phi
  integer, dimension(:), allocatable, intent(out) :: i_elms

  real(C_DOUBLE), dimension(ND) :: min_bb, max_bb
  integer(C_INT) :: num_elements
  integer(C_int), dimension(:), allocatable :: i_nearby_C

  if (R .ne. R .or. Z .ne. Z .or. phi .ne. phi) then
    write(*,*) "Warning: NaN supplied for R or Z in elements_containing_point, returning 0 elements"
    allocate(i_elms(0))
    return
  end if

  if (.not. rtree_initialized) then
    write(*,*) "Warning: RTree not initialised, exiting"
    stop 11
  end if

  min_bb (1) = real(R, kind=C_DOUBLE)
  max_bb (1) = real(R, kind=C_DOUBLE)

  min_bb (2) = real(Z, kind=C_DOUBLE)
  max_bb (2) = real(Z, kind=C_DOUBLE)

#if STELLARATOR_MODEL
  min_bb (3) = real(phi, kind=C_DOUBLE)
  max_bb (3) = real(phi, kind=C_DOUBLE)
#endif

  ! This calls the search routine twice! To get around that either pass a large enough array alway
  ! or implement it as a mask/bitfield of the total number of elements.
  num_elements = int(num_elements_in_rect(min_bb, max_bb))
  allocate(i_nearby_C(num_elements), i_elms(num_elements))
  num_elements = int(elements_in_rect(min_bb, max_bb, i_nearby_C))
  i_elms = int(i_nearby_C(1:num_elements))
end subroutine elements_containing_point


pure function get_vertex_pos_in_rtree_plane(x) result(pos)
  use phys_module, only: i_plane_rtree
  use basis_at_gaussian, only: HZ_coord
  implicit none

  real*8, intent(in)    :: x(n_coord_tor, 2)
  real*8   :: pos(2)
  integer  :: i

  do i=1,2
    pos(i) = sum(x(1:n_coord_tor,i)*HZ_coord(1:n_coord_tor, i_plane_rtree))
  end do
end function get_vertex_pos_in_rtree_plane

!> calculates the basis functions at the Gaussian points
pure function get_arbitrary_HZ_coord(tree_slices_requested) result(arbitrary_HZ_coord)
  use constants, only: PI
  use phys_module, only: n_coord_tor, n_coord_period, mode_coord

  implicit none

  integer, intent(in) :: tree_slices_requested

  ! --- local variables
  integer :: k,i
  real*8  :: phi
  real*8 :: arbitrary_HZ_coord (n_coord_tor,tree_slices_requested)

  do k=1,tree_slices_requested

    phi = 2.d0*PI*float(k-1)/float(tree_slices_requested) / float(n_coord_period)

    arbitrary_HZ_coord(1,k)   = 1.d0

    do i=1,(n_coord_tor-1)/2
      arbitrary_HZ_coord(2*i,k)      = + cos(mode_coord(2*i)  *phi)
      arbitrary_HZ_coord(2*i+1,k)    = - sin(mode_coord(2*i+1)*phi)
    enddo
  enddo
end function get_arbitrary_HZ_coord


end module mod_element_rtree
