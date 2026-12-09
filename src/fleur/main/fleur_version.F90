!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions 
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
module m_fleur_version
    use m_compile_descr
    use m_constants
    use m_juDFT
    use m_check_arguments
    use m_types_xml
    use m_available_solvers, only: solvers_json
!$  use omp_lib
    implicit none
    private
    public fleur_version, fleur_features
  contains
    subroutine fleur_version()
  
      character(:), allocatable:: infostring, additional_info, omp_string
      character(len=10) :: outputVersionString
      integer :: omp
      type(t_xml)::xml

      omp = 1
      if (.NOT. judft_was_argument("-version")) return

      !now print version info and help on command line arguments:
      call get_compile_desc_string(infostring)
      write(*,'(a)') infostring
      write(outputVersionString,'(a,i0)') '0.', xml%currentversionNumber

      !$ omp=omp_get_max_threads()
      if (omp==1) then
        omp_string = "   OpenMP  : False"
      else
        omp_string = "   OpenMP  : True"
      endif
      additional_info = "Libraries:"//new_LINE("a")// &
#ifdef CPP_MPI
                      "   MPI     : True"//new_LINE("a")// &
#else
                      "   MPI     : False"//new_LINE("a")// &
#endif

#ifdef _OPENACC
                      "   OpenMP  : False"//new_LINE("a")// &
                      "   OpenACC : True"//new_LINE("a")// &
#else
                      trim(omp_string)//new_LINE("a")// &
                      "   OpenACC : False"//new_LINE("a")// &
#endif
#ifdef CPP_HDF
                      "   HDF5    : True"//new_LINE("a")// &
#else
                      "   HDF5    : False"//new_LINE("a")// &
#endif
#ifdef CPP_LIBXC
                      "   LibXC   : True"//new_LINE("a")// &
#else
                      "   LibXC   : False"//new_LINE("a")// &
#endif
                      "   Diagonalization: lapack" &
#ifdef CPP_SCALAPACK
                      //",scalapack"&
#endif
#ifdef CPP_ELPA_ONENODE
                      //",elpa_1node"&
#endif
#ifdef CPP_ELPA
                      //",elpa"&
#endif
#ifdef CPP_CHASE
                      //",chase"&
#endif
#ifdef CPP_MAGMA
                      //",magma"&
#endif
#ifdef CPP_GPU
                      //",cusolver"&
#endif
                      //new_LINE("a")//&
                      "Default XML file version :  "//TRIM(outputVersionString)

      write(*,'(a)') additional_info

      CALL juDFT_end("Version output completed")
    end subroutine

    !> 'fleur -features': what this executable was built with, as one JSON object for programs that set up
    !> and check calculations (aiida-fleur). Unlike -version it reports every feature that decides which
    !> calculations the build can run, from the compile-time switches only, and names the eigensolvers
    !> as -diag accepts them. The object starts with a line '{' and ends with a line '}'.
    !> Bump "fleur_features" when the meaning of a key changes; adding keys needs no bump.
    subroutine fleur_features()
      character(:), allocatable :: gitdesc, githash, gitbranch, compile_date, compile_user, compile_host
      character(:), allocatable :: compile_flags, link_flags, fft
      character(len=10) :: xml_version
      type(t_xml) :: xml

      if (.NOT. judft_was_argument("-features")) return

      call get_compile_desc(gitdesc, githash, gitbranch, compile_date, compile_user, compile_host, &
                            compile_flags, link_flags)
      write(xml_version, '(a,i0)') '0.', xml%currentversionNumber

      fft = '"inbuilt"'
#ifdef CPP_FFTW
      fft = fft//', "fftw"'
#endif
#ifdef CPP_FFT_MKL
      fft = fft//', "mkl"'
#endif
#ifdef CPP_SPFFT
      fft = fft//', "spfft"'
#endif

      write(*, '(a)') '{'
      write(*, '(a)') '  "fleur_features": 1,'
      write(*, '(a)') '  "program": "'//program_name()//'",'
      write(*, '(a)') '  "version": "'//json_escape(trim(version_const))//'",'
      write(*, '(a)') '  "git": {"describe": "'//json_escape(trim(gitdesc))//'", "branch": "'// &
                      json_escape(trim(gitbranch))//'", "hash": "'//json_escape(trim(githash))//'"},'
      write(*, '(a)') '  "compiled": {"date": "'//json_escape(trim(compile_date))//'", "user": "'// &
                      json_escape(trim(compile_user))//'", "host": "'//json_escape(trim(compile_host))//'"},'
      write(*, '(a)') '  "features": {'
      write(*, '(a)') '    "mpi": '//&
#ifdef CPP_MPI
                      'true,'
#else
                      'false,'
#endif
      write(*, '(a)') '    "hdf5": '//&
#ifdef CPP_HDF
                      'true,'
#else
                      'false,'
#endif
      write(*, '(a)') '    "libxc": '//&
#ifdef CPP_LIBXC
                      'true,'
#else
                      'false,'
#endif
      write(*, '(a)') '    "wannier90": '//&
#ifdef CPP_WANNLIB_API
                      'true,'
#else
                      'false,'
#endif
      write(*, '(a)') '    "edsolver": '//&
#ifdef CPP_EDSOLVER
                      'true,'
#else
                      'false,'
#endif
      write(*, '(a)') '    "openmp": '//&
#ifdef _OPENMP
                      'true,'
#else
                      'false,'
#endif
      write(*, '(a)') '    "openacc": '//&
#ifdef _OPENACC
                      'true,'
#else
                      'false,'
#endif
      write(*, '(a)') '    "gpu": '//&
#ifdef CPP_GPU
                      'true'
#else
                      'false'
#endif
      write(*, '(a)') '  },'
      write(*, '(a)') '  "diagonalization": '//solvers_json()//','
      write(*, '(a)') '  "fft": ['//fft//'],'
      write(*, '(a)') '  "default_xml_version": "'//trim(xml_version)//'"'
      write(*, '(a)') '}'

      CALL juDFT_end("Feature output completed")
    end subroutine fleur_features

    !> The name the executable was started with, without directory and _MPI suffix (fleur, gfleur, gfprep).
    function program_name() result(name)
      character(:), allocatable :: name
      character(len=1024) :: arg0
      integer :: slash

      call get_command_argument(0, arg0)
      slash = index(arg0, '/', back=.true.)
      name = trim(arg0(slash + 1:))
      if (len(name) > 4) then
        if (name(len(name) - 3:) == '_MPI') name = name(:len(name) - 4)
      end if
      name = json_escape(name)
    end function program_name

    !> A string with backslashes and double quotes escaped, for a JSON string value.
    function json_escape(text) result(escaped)
      character(len=*), intent(in) :: text
      character(:), allocatable :: escaped
      integer :: i

      escaped = ''
      do i = 1, len(text)
        !achar(92) is the backslash, which some compilers treat as an escape in a literal
        if (text(i:i) == '"' .or. text(i:i) == achar(92)) then
          escaped = escaped//achar(92)//text(i:i)
        else if (iachar(text(i:i)) >= 32) then
          escaped = escaped//text(i:i)
        end if
      end do
    end function json_escape

end module