Getting Started
===============

Requirements & Compatibility
----------------------------

``PAINTER.jl`` is tested and fully compatible with **Julia 1.10 LTS** (and modern Julia 1.x releases).

Package dependencies are managed via ``Project.toml``:

* `OptimPackNextGen.jl <https://github.com/emmt/OptimPackNextGen.jl>`_: Julia interface for solving the phase proximal operator.
* `OIFITS.jl <https://github.com/emmt/OIFITS.jl>`_: Julia support for OI-FITS v2 (optical interferometry data format).
* `NFFT.jl <https://github.com/tknopp/NFFT.jl>`_: Julia implementation of the Non-equidistant Fast Fourier Transform.
* `Wavelets.jl <https://github.com/JuliaDSP/Wavelets.jl>`_: Fast wavelet transforms.
* `JLD2.jl <https://github.com/JuliaIO/JLD2.jl>`_: For saving and loading PAINTER data structures.
* `PyPlot.jl <https://github.com/JuliaPy/PyPlot.jl>`_: Optional package for interactive 3D and residual plot displays.

Installation
------------

To activate and instantiate ``PAINTER.jl`` in Julia 1.10, run from a Julia session:

.. code:: julia

  using Pkg
  Pkg.activate(".")
  Pkg.instantiate()

and relax!

Usage
-----

To load the ``PAINTER.jl`` module, type from a Julia session:

.. code:: julia

    using PAINTER

If ``PyPlot`` is installed, it will be automatically loaded for graphical visualization when ``aff = true``.

Parallelization
---------------

Iteration steps of ``PAINTER.jl`` are parallelized using ``Distributed`` and ``SharedArrays``.
To use parallel computing across worker processes, start Julia with multiple worker threads or processes:

.. code:: julia

    $ julia -p 4 --project
    julia> using PAINTER

Path to ``OptimPackNextGen`` options
------------------------------------

The file ``optpckpt.jl`` located in source file of ``PAINTER`` contains all OptimPackNextGen parameters for the phase proximal operator.
