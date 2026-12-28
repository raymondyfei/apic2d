# APIC2D Executable

append_files (Headers "h" .)
append_files (Sources "cpp" .)
append_files (Sources "c" .)

option(SINGLE_THREADED "simulate with single thread only" OFF)

if(EMSCRIPTEN)
  set(SINGLE_THREADED ON)
else()
  # Locate OpenGL
  find_package (OpenGL REQUIRED)
  if (OPENGL_FOUND)
    include_directories (${OPENGL_INCLUDE_DIR})
    set (APIC2D_LIBRARIES ${APIC2D_LIBRARIES} ${OPENGL_LIBRARIES})
  else (OPENGL_FOUND)
    message (SEND_ERROR "Unable to locate OpenGL")
  endif (OPENGL_FOUND)

  if(WIN32)
    set (APIC2D_LIBRARIES_RELEASE ${APIC2D_LIBRARIES} "${THIRDPARTY_WIN64_COMMON_LIBRARIES_PATH}/freeglut.lib")
    set (APIC2D_LIBRARIES_DEBUG ${APIC2D_LIBRARIES} "${THIRDPARTY_WIN64_COMMON_LIBRARIES_PATH}/freeglutd.lib")
  else()
    # Locate GLUT
    find_package (FreeGLUT REQUIRED)
    if (FREEGLUT_FOUND)
      include_directories (${FREEGLUT_INCLUDE_DIR})
      set (APIC2D_LIBRARIES ${APIC2D_LIBRARIES} ${FREEGLUT_LIBRARIES})
    else ()
      message (SEND_ERROR "Unable to locate FreeGLUT")
    endif ()

    if ((NOT SINGLE_THREADED) AND CMAKE_CXX_COMPILER MATCHES "/Xcode")
      set(USE_TBB ON CACHE BOOL "" FORCE)
    endif()
  endif ()

  if(NOT SINGLE_THREADED)
    # Use TBB by default.
    option(USE_TBB "parallelize with TBB" ON)
    if (USE_TBB)
      if(WIN32)
        set (APIC2D_LIBRARIES_RELEASE ${APIC2D_LIBRARIES_RELEASE} "${THIRDPARTY_WIN64_COMMON_LIBRARIES_PATH}/tbb.lib")
        set (APIC2D_LIBRARIES_DEBUG ${APIC2D_LIBRARIES_DEBUG} "${THIRDPARTY_WIN64_COMMON_LIBRARIES_PATH}/tbb_debug.lib")
      else()
        find_package (TBB QUIET)
        if (TBB_FOUND)
          include_directories (${TBB_INCLUDE_DIRS})
          set (APIC2D_LIBRARIES ${APIC2D_LIBRARIES} ${TBB_LIBRARIES})
        else (TBB_FOUND)
          message(WARNING "TBB not found. Building APIC2D single-threaded.")
          set(SINGLE_THREADED ON)
        endif (TBB_FOUND)  
      endif()
    endif()
  endif()

  if(CMAKE_HOST_SYSTEM_PROCESSOR MATCHES "arm64")
    # AArch64 always has NEON; -mfpu is AArch32-only and rejected by Apple clang.
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -mcpu=native")
  else()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
  endif()  
endif()

add_executable (APIC2D ${Headers} ${Templates} ${Sources})

if(EMSCRIPTEN)
  # SINGLE_FILE embeds Wasm in the link output. Keep the launcher separate.
  set_target_properties(APIC2D PROPERTIES SUFFIX ".js")
  target_link_options(APIC2D PRIVATE
    -sLEGACY_GL_EMULATION=1 -sGL_FFP_ONLY=1 -sSINGLE_FILE=1)
  if(EMSCRIPTEN_VERSION VERSION_GREATER_EQUAL "4.0.18")
    # Keep the previous base64 encoding for hosts without a UTF-8 charset.
    target_link_options(APIC2D PRIVATE -sSINGLE_FILE_BINARY_ENCODE=0)
  endif()
  if(EMSCRIPTEN_VERSION VERSION_EQUAL "7.0.1")
    set(gl_init "${PROJECT_SOURCE_DIR}/cmake/emscripten_legacy_gl_init.js")
    target_link_options(APIC2D PRIVATE --js-library "${gl_init}")
    set_property(TARGET APIC2D APPEND PROPERTY LINK_DEPENDS "${gl_init}")
  endif()
  set(controls "${CMAKE_CURRENT_SOURCE_DIR}/controls.js")
  target_link_options(APIC2D PRIVATE --pre-js "${controls}" -sEXPORTED_RUNTIME_METHODS=requestFullscreen)
  set_property(TARGET APIC2D APPEND PROPERTY LINK_DEPENDS "${controls}")
  configure_file(APIC2D.html APIC2D.html COPYONLY)
endif()

if(SINGLE_THREADED)
  target_compile_definitions(APIC2D PRIVATE SINGLE_THREADED)
endif()

if (USE_TBB AND NOT SINGLE_THREADED)
  target_compile_definitions(APIC2D PRIVATE USE_TBB)
  set_property(TARGET APIC2D PROPERTY CXX_STANDARD 14)
else ()
  set_property(TARGET APIC2D PROPERTY CXX_STANDARD 17)
endif ()

if (WIN32)
  add_dependencies (APIC2D DllCopy)
  target_link_libraries (APIC2D optimized ${APIC2D_LIBRARIES_RELEASE} )
  target_link_libraries (APIC2D debug ${APIC2D_LIBRARIES_DEBUG} )
else()
  target_link_libraries (APIC2D ${APIC2D_LIBRARIES} )
endif ()

