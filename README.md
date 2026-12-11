<div align="center">
<img src="https://www.flapw.de/rel/img/fleur.gif"  width="220">


Welcome to the source code of FLEUR
=====================

[Homepage and Documentation](https://www.flapw.de)
</div>

## Table of contents

- [Installation of FLEUR](#installation-of-FLEUR)
- [Using the FLEUR git repository](#fleur-git-repository)
- [Contributing](#contributing)

## Installation of FLEUR

The recommended way to install and use FLEUR is [fleur-install](https://www.flapw.de/develop/ecosystem/fleur-install/).
It clones, configures and compiles FLEUR, keeps several builds side by side and sets up the environment.

Install fleur-install itself with:
```
curl -fsSL https://iffgit.fz-juelich.de/fleur/fleur-install/-/raw/main/install.sh | sh
```
Then open a new shell and run:
```
fleur-install config auto      # find compilers, cmake, git, Python
fleur-install install fleur    # clone, configure.sh, compile
```

The input generator `inpgen` is no longer part of FLEUR. It is replaced by
pyfleur, which fleur-install installs together with an `inpgen` command:
```
fleur-install install pyfleur
```

If you prefer to build FLEUR by hand, clone the repository (see [above](#fleur-git-repository)) and run
`./configure.sh` followed by `make -j` in the `build` directory (`./configure.sh -h` lists all options).
The first call of `configure.sh` only shows a pointer to fleur-install; run it a second time to configure.

For further information on using FLEUR, please check the [Documentation](https://www.flapw.de).

## FLEUR git repository

The primary git-repository of FLEUR can be found on the [iffgit-Server at FZ-Jülich](https://iffgit.fz-juelich.de/fleur/fleur/).

You can clone the repository by using:
```
git clone https://iffgit.fz-juelich.de/fleur/fleur.git
```

If you are a FLEUR developer you should use
```
git clone gitlab@iffgit.fz-juelich.de:fleur/fleur.git
```
to be able to push changes back to the server. If you are not a developer yet but want to contribute, please contact [Gregor](g.michalicek@fz-juelich.de) or [Daniel](d.wortmann@fz-juelich.de).

Please note, that the default branch you will see after cloning the repository is the 'develop' branch. In general you might find 
the following branches on the server.

* develop: this is the default branch with the most up-to-date version of FLEUR. Small changes and developments should be committed 
directly into this branch. When doing so you should try to keep the code operational. It should still compile and the test should run. 
* release: this branch collects the official releases. You cannot commit to this branch.
* stable: this branch contains snapshots of the development branch considered "stable".

In addition several other branches can/will be present corresponding to features currently under development. If you start your own larger development
it can be advisable to create your own branch. In this case you should try to follow changes in 'develop' by frequently merging 'develop' into your branch
and you should create a merge request with 'develop' as soon as you are finished or reached some usefull state in your development.


## Contributing

FLEUR is an open source code under the [MIT-license](https://iffgit.fz-juelich.de/fleur/fleur/blob/develop/LICENSE).

Your are very welcome to contribute to its development. If you need help or access to the git repository, 
please contact [Gregor](g.michalicek@fz-juelich.de) or [Daniel](d.wortmann@fz-juelich.de).
