from typing import Union, Optional, Any, TextIO, Generator
import logging
import os
import posixpath
import shutil
import pathlib
from datetime import datetime
import tarfile
import gzip
import time

from pydock.prep.protein.common.util import validate_variable_type


#
logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)


#
INDOCK_FILE_NAME = "INDOCK"


def create_relative_symlink(target: str, link_name: str, target_is_directory: bool) -> None:
    # Convert target and link_name to absolute paths
    target_absolute = pathlib.Path(target).resolve()
    link_name_absolute = pathlib.Path(link_name).resolve()

    # Calculate the relative path from link_name to target
    target_relative = os.path.relpath(target_absolute, start=link_name_absolute.parent)

    # Create the symbolic link
    os.symlink(target_relative, link_name_absolute, target_is_directory=target_is_directory)


class FileSystemEntity(object):
    """E.g., file, directory, symlink"""

    def __init__(self, path: str, validate_existence: bool = False):
        self.path = path

        if validate_existence:
            if not os.path.exists(self.path):
                raise FileNotFoundError(f"Path `{self.path}` does not exist.")

    def __str__(self):
        return self.path

    def __repr__(self):
        return self.path

    @property
    def path(self):
        return self._path

    @path.setter
    def path(self, path):
        self.validate_path(path)
        self._path = os.path.abspath(path)

    @property
    def name(self):
        raise NotImplementedError

    @property
    def exists(self):
        raise NotImplementedError

    @property
    def validate_existence(self):
        raise NotImplementedError

    @staticmethod
    def validate_path(file_path):
        validate_variable_type(file_path, allowed_instance_types=(str,))
        return file_path  # TODO: think more about this


class Dir(FileSystemEntity):
    """#TODO"""

    def __init__(self, path: str, validate_existence: bool = False, create: bool = False, reset: bool = False):
        super().__init__(path=path, validate_existence=validate_existence)

        #
        if create:
            self.create(reset=reset)

    @property
    def name(self):
        return Dir.extract_dir_name_from_dir_path(self.path)

    @staticmethod
    def extract_dir_name_from_dir_path(dir_path: str):
        return os.path.basename(dir_path)

    @property
    def exists(self):
        return Dir.dir_exists(self.path)

    @property
    def validate_existence(self):
        if not self.exists:
            raise Exception(f"Dir {self.path} does not exist.")

    @staticmethod
    def dir_exists(dir_path: str):
        return os.path.isdir(dir_path)

    def create(self, reset: bool = False):
        """#TODO"""
        if reset:
            self.delete()
            pathlib.Path(self.path).mkdir(parents=True, exist_ok=True)
            logger.debug(f"Reset directory {self}.")
        else:
            if os.path.exists(self.path):
                logger.debug(
                    f"Tried to create directory {self} with reset=False but directory already exists."
                )
            else:
                pathlib.Path(self.path).mkdir(parents=True, exist_ok=True)
                logger.debug(f"Created directory {self}")

    def delete(self):
        self.delete_dir(self.path)

    def reset(self):
        self.create(reset=True)

    def copy_in_file(self, src_file_path: str, dst_file_name: Optional[str] = None, overwrite: bool = True):
        """#TODO"""
        File.validate_file_exists(src_file_path)

        if dst_file_name is None:
            dst_file_name = File.get_file_name_of_file(src_file_path)
        dst_file = File(path=os.path.join(self.path, dst_file_name))
        dst_file.copy_from(src_file_path=src_file_path, overwrite=overwrite)

        return dst_file

    @staticmethod
    def delete_dir(dir_path: str) -> None:
        if os.path.exists(dir_path):
            shutil.rmtree(dir_path, ignore_errors=True)
            logger.debug(f"Deleted directory `{dir_path}`.")

    @staticmethod
    def reset_directory_cache(dir_path: str) -> None:
        """Reset the cache of files in the directory so that we can check for new files without dealing with distributed file system issues."""
        with os.scandir(dir_path):
            pass
        time.sleep(0.01)

    @staticmethod
    def validate_obj_is_dir(obj: Any) -> None:
        validate_variable_type(obj, allowed_instance_types=(Dir,))


class File(FileSystemEntity):
    """#TODO"""

    def __init__(self, path: str, validate_existence: bool = False):
        super().__init__(path=path, validate_existence=validate_existence)

    @property
    def name(self):
        return File.get_file_name_of_file(self.path)

    @property
    def datetime_last_modified(self):
        return self.get_datetime_file_was_last_modified(self.path)

    @staticmethod
    def get_file_name_of_file(file_path: str):
        File.validate_path(file_path)
        return os.path.basename(os.path.abspath(file_path))

    @staticmethod
    def get_dir_path_of_file(file_path: str):
        File.validate_path(file_path)
        return os.path.dirname(os.path.abspath(file_path))

    @property
    def exists(self):
        return File.file_exists(self.path)

    @property
    def validate_existence(self):
        if not self.exists:
            raise Exception(f"File {self.path} does not exist.")

    @property
    def is_empty(self):
        return self.file_is_empty(self.path)

    def copy_from(self, src_file_path: str, overwrite: bool = True):
        self.copy_file(
            src_file_path=src_file_path, dst_file_path=self.path, overwrite=overwrite
        )

    def delete(self):
        self.delete_file(self.path)

    def validate_is_not_empty(self):
        if self.is_empty:
            raise Exception(f"File is empty: {self}")

    def read_lines(self):
        return self.read_file_lines(self.path)

    @property
    def is_gzipped(self):
        return self.file_is_gzipped(self.path)

    @staticmethod
    def get_datetime_file_was_last_modified(file_path: str):
        File.validate_file_exists(file_path)

        datetime_last_modified = datetime.fromtimestamp(os.stat(file_path).st_mtime)
        logger.debug(f"File {file_path} was last modified at: {datetime_last_modified}")
        return datetime_last_modified

    @staticmethod
    def get_file_size(file_path: str):
        File.validate_file_exists(file_path)

        file_size = os.path.getsize(file_path)
        logger.debug(f"File {file_path} has file size: {file_size}")
        return file_size

    @staticmethod
    def file_is_empty(file_path: str):
        file_size = File.get_file_size(file_path)
        return file_size == 0

    @staticmethod
    def copy_file(src_file_path: str, dst_file_path: str, overwrite: bool = True):
        """#TODO"""
        File.validate_file_exists(src_file_path)
        File.validate_path(dst_file_path)

        #
        if os.path.isfile(dst_file_path):
            if overwrite:
                os.remove(dst_file_path)
                shutil.copyfile(
                    src_file_path,
                    dst_file_path,
                )
                logger.debug(f"File {dst_file_path} overwritten by {src_file_path}.")
        else:
            logger.debug(f"File {src_file_path} copied to {dst_file_path}")
            shutil.copyfile(
                src_file_path,
                dst_file_path,
            )

    @staticmethod
    def delete_file(file_path: str):
        File.validate_path(file_path)
        if File.file_exists(file_path):
            os.remove(file_path)
            logger.debug(f"Deleted file {file_path}.")
        else:
            logger.debug(f"Tried to delete file {file_path} but it doesn't exist.")

    @staticmethod
    def files_differ(file_path_1: str, file_path_2: str, verbose: bool = False):
        """#TODO"""
        File.validate_file_exists(file_path_1)
        File.validate_file_exists(file_path_2)

        with open(file_path_1, "r") as f:
            a = set(f.readlines())
        with open(file_path_2, "r") as f:
            b = set(f.readlines())

        diff = [f"-\t{x}" if x in a else f"+\t{x}" for x in list(a ^ b)]

        if verbose:
            diff_str = "\n".join(diff)
            logger.debug(f"Diff between {file_path_1} and {file_path_2}:\n{diff_str}")

        return len(diff) != 0

    @staticmethod
    def file_exists(file_path: str):
        File.validate_path(file_path)
        return os.path.isfile(file_path)

    @staticmethod
    def read_file_lines(file_path: str):
        with open(file_path, "r") as f:
            lines = [line.strip() for line in f.readlines()]
        return lines

    @staticmethod
    def file_is_gzipped(file_path: str):
        with open(file_path, "rb") as f:
            return f.read(2) == b"\x1f\x8b"

    @staticmethod
    def validate_file_exists(file_path: str):
        if not File.file_exists(file_path):
            raise FileNotFoundError(f"File {file_path} does not exist.")

    @staticmethod
    def validate_file_is_not_empty(file_path: str):
        File.validate_file_exists(file_path)
        if File.file_is_empty(file_path):
            raise Exception(f"File {file_path} is empty.")

    def open_file(self) -> Union[TextIO, gzip.GzipFile, tarfile.TarFile]:
        _, file_extension = os.path.splitext(self.path)

        if file_extension == '.tar.gz' or file_extension == '.tgz':  # tarball
            return tarfile.open(self.path, "r:gz")
        elif file_extension == '.gz':  # gzip
            return gzip.open(self.path, 'rt')  # 'rt' mode for reading text files
        else:
            return open(self.path, 'r')


class LogFile(File):
    """#TODO"""

    def __init__(self, path: str, validate_existence: bool = False):
        super().__init__(path=path, validate_existence=validate_existence)


class IndockFile(File):
    """
    The INDOCK file is the main parameters file for the DOCK program.

    `indock_file_generation_dict` corresponds to the key-values of blastermaster_config.yaml
    """

    def __init__(self, path: str, validate_existence: bool = False):
        super().__init__(path=path, validate_existence=validate_existence)

    def write(
        self,
        dock_files,
        indock_file_generation_dict,
        dock_files_dir_name="dockfiles",
        flex_groups=None,
        flex_0_file=None,
        use_flex=False,
        flexible_penalty_m=None,
    ):
        """takes a bunch of config, writes an appropriate INDOCK file"""
        if flex_groups is None:
            flex_groups = []

        def get_yes_or_no(boolean):
            if boolean:
                return "yes"
            else:
                return "no"

        #
        File.validate_file_exists(dock_files.electrostatics_phi_size_file.path)
        with open(dock_files.electrostatics_phi_size_file.path, "r") as f:
            try:
                phi_size = int(f.readline().strip())
            except Exception as e:
                raise Exception(
                    "Problem encountered while reading electrostatics phi size file. Check electrostatics phi size file."
                )

        # TODO: parametrize dock version
        header = f"""DOCK 3.8 parameter
#####################################################
# NOTE: split_database_index is reserved to specify a list of files
# defults for large scale docking.
ligand_atom_file               {indock_file_generation_dict['ligand_atom_file']}
#####################################################
#                             OUTPUT
output_file_prefix            {indock_file_generation_dict['output_file_prefix']}
#####################################################
#                             MATCHING
match_method                  {indock_file_generation_dict['match_method']}
distance_tolerance            {indock_file_generation_dict['distance_tolerance']}
match_goal                    {indock_file_generation_dict['match_goal']}
distance_step                 {indock_file_generation_dict['distance_step']}
distance_maximum              {indock_file_generation_dict['distance_maximum']}
timeout                       {indock_file_generation_dict['timeout']}
nodes_maximum                 {indock_file_generation_dict['nodes_maximum']}
nodes_minimum                 {indock_file_generation_dict['nodes_minimum']}
bump_maximum                  {indock_file_generation_dict['bump_maximum']}
bump_rigid                    {indock_file_generation_dict['bump_rigid']}
mol2_score_maximum            {indock_file_generation_dict['mol2_score_maximum']}
#####################################################
#                             COLORING
chemical_matching             {get_yes_or_no(indock_file_generation_dict['chemical_matching'])}
case_sensitive                {get_yes_or_no(indock_file_generation_dict['case_sensitive'])}
#####################################################
#                             SEARCH MODE
atom_minimum                  {indock_file_generation_dict['atom_minimum']}
atom_maximum                  {indock_file_generation_dict['atom_maximum']}
number_save                   {indock_file_generation_dict['number_save']}
number_write                  {indock_file_generation_dict['number_write']}
flush_int                     {indock_file_generation_dict['flush_int']}
#molecules_maximum            100000
check_clashes                 {get_yes_or_no(indock_file_generation_dict['check_clashes'])}
do_premax                     {get_yes_or_no(indock_file_generation_dict['do_premax'])}
do_clusters                   {get_yes_or_no(indock_file_generation_dict['do_clusters'])}
#####################################################
#                             SCORING
ligand_desolvation            {indock_file_generation_dict['ligand_desolvation']}
#vdw_maximum                   1.0e10
ligand_desolv_scale           {indock_file_generation_dict['ligand_desolv_scale']}
electrostatic_scale           {indock_file_generation_dict['electrostatic_scale']}
vdw_scale                     {indock_file_generation_dict['vdw_scale']}
internal_scale                {indock_file_generation_dict['internal_scale']}
per_atom_scores               {get_yes_or_no(indock_file_generation_dict['per_atom_scores'])}
##################################################### 
#                             DOCKovalent 
dockovalent                   {get_yes_or_no(indock_file_generation_dict['dockovalent'])}
bond_len                      {indock_file_generation_dict['bond_len']}
bond_ang1                     {indock_file_generation_dict['bond_ang1']}
bond_ang2                     {indock_file_generation_dict['bond_ang2']}
len_range                     {indock_file_generation_dict['len_range']}
len_step                      {indock_file_generation_dict['len_step']}
ang1_range                    {indock_file_generation_dict['ang1_range']}
ang2_range                    {indock_file_generation_dict['ang2_range']}
ang1_step                     {indock_file_generation_dict['ang1_step']}
ang2_step                     {indock_file_generation_dict['ang2_step']}
#####################################################
#                    MINIMIZATION
minimize                      {get_yes_or_no(indock_file_generation_dict['minimize'])}
sim_itmax                     {indock_file_generation_dict['sim_itmax']}
sim_trnstep                   {indock_file_generation_dict['sim_trnstep']}
sim_rotstep                   {indock_file_generation_dict['sim_rotstep']}
sim_need_to_restart           {indock_file_generation_dict['sim_need_to_restart']}
sim_cnvrge                    {indock_file_generation_dict['sim_cnvrge']}
min_cut                       {indock_file_generation_dict['min_cut']}
iseed                         {indock_file_generation_dict['iseed']}
##################################################### 
##                 Monte Carlo OPTIMIZATION
#monte_carlo                   no 
#mc_itmax                      500
#mc_accpt                      250
#mc_temp                       298.15
#mc_trnstep                    0.2
#mc_rotstep                    5.0
#mc_iseed                      777
#####################################################
# INPUT FILES / THINGS THAT CHANGE
"""

        #
        with open(self.path, "w", newline="\n") as f:  # read by DOCK on Linux
            f.write(header)
            f.write(
                f"receptor_sphere_file          {posixpath.join('..', dock_files_dir_name, dock_files.matching_spheres_file.name)}\n"
            )
            f.write(
                f"vdw_parameter_file            {posixpath.join('..', dock_files_dir_name, dock_files.vdw_parameters_file.name)}\n"
            )
            f.write(f"delphi_nsize                  {phi_size}\n")
            if not use_flex:  # normal docking, no flexible sidechains
                f.write(
                    f"flexible_receptor             {get_yes_or_no(indock_file_generation_dict['flexible_receptor'])}\n"
                )
                f.write(
                    f"total_receptors               {indock_file_generation_dict['total_receptors']}\n"
                )
                f.write("############## grids/data for one receptor\n")
                f.write(
                    f"rec_number                    {indock_file_generation_dict['rec_number']}\n"
                )
                f.write(
                    f"rec_group                     {indock_file_generation_dict['rec_group']}\n"
                )
                f.write(
                    f"rec_group_option              {indock_file_generation_dict['rec_group_option']}\n"
                )
                f.write(
                    f"solvmap_file                  {posixpath.join('..', dock_files_dir_name, dock_files.ligand_desolvation_heavy_file.name)}\n"
                )
                f.write(
                    f"hydrogen_solvmap_file         {posixpath.join('..', dock_files_dir_name, dock_files.ligand_desolvation_hydrogen_file.name)}\n"
                )
                f.write(
                    f"delphi_file                   {posixpath.join('..', dock_files_dir_name, dock_files.electrostatics_trim_phi_file.name)}\n"
                )
                f.write(
                    f"chemgrid_file                 {posixpath.join('..', dock_files_dir_name, dock_files.vdw_file.name)}\n"
                )
                f.write(
                    f"bumpmap_file                  {posixpath.join('..', dock_files_dir_name, dock_files.vdw_bump_map_file.name)}\n"
                )
                f.write("#####################################################\n")
                f.write("#                             STRAIN\n")
                f.write(
                    f"check_strain                  {get_yes_or_no(indock_file_generation_dict['check_strain'])}\n"
                )
                f.write(
                    f"total_strain                  {indock_file_generation_dict['total_strain']}\n"
                )
                f.write(
                    f"max_strain                    {indock_file_generation_dict['max_strain']}\n"
                )
                f.write("############## end of INDOCK\n")
            else:  # flexible docking
                raise NotImplementedError
                # TODO
                """
                # flex_groups contains relevant data
                total_groups = [len(sub_group) for sub_group in flex_groups]
                f.write("flexible_receptor             yes\n")
                f.write("score_each_flex               yes\n")
                f.write(f"total_receptors               {str(total_groups)}\n")
                for i, sub_group in enumerate(flex_groups):
                    for j, one_rec in enumerate(sub_group):
                        energy = util.occupancy_to_energy(one_rec[1], flexible_penalty_m)
                        f.write("############## grids/data for one receptor\n")
                        f.write(f"## residues: {str(one_rec[2])}{one_rec[3]}\n")
                        f.write(f"## occupancy: {str(one_rec[1])}\n")
                        f.write(
                            f"## energy: {str(util.occupancy_to_energy(one_rec[1], 1.0))}\n"
                        )
                        f.write(f"## multiplier: {str(flexible_penalty_m)}\n")
                        f.write(f"## penalty: {str(energy)}\n")
                        f.write(f"rec_number                    {str(one_rec[0])}\n")
                        f.write(f"rec_group                     {str(i + 1)}\n")
                        f.write(f"rec_group_option              {str(j + 1)}\n")
                        f.write(f"rec_energy                    {str(energy)}\n")
                        f.write(
                            f"solvmap_file                  {os.path.join(output_dir.path, str(one_rec[0]), ligand_desolvation_pdb_outfile.path + ligand_desolvation_heavy_name)}\n"
                        )
                        f.write(
                            f"hydrogen_solvmap_file         {os.path.join(output_dir.path, str(one_rec[0]), ligand_desolvation_pdb_outfile.path + ligand_desolvation_hydrogen_name)}\n"
                        )
                        if (flex_0_file is None) or (
                            (str(one_rec[0]), "electrostatics")
                            not in flex_0_file  # TODO: this will cause an error since flex_0_file is potentially None
                        ):
                            f.write(
                                f"delphi_file                   {os.path.join(output_dir.path, str(one_rec[0]), dock_files.electrostatics_trim_phi_file.path)}\n"
                            )
                        else:  # means we are using implicitly 0 grid here, just write 0
                            f.write("delphi_file                   0\n")
                        f.write(
                            f"chemgrid_file                 {os.path.join(output_dir.path, str(one_rec[0]), vdw_prefix + '.vdw')}\n"
                        )
                        f.write(
                            f"bumpmap_file                  {os.path.join(output_dir.path, str(one_rec[0]), vdw_prefix + '.bmp')}\n"
                        )
                f.write("############## end of INDOCK\n")
                """
