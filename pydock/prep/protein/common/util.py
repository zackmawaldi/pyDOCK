from typing import TypeVar, Callable, Iterable, Hashable, Any, ParamSpec
from dataclasses import fields
import subprocess
import logging
import os
import hashlib
import inspect
from functools import reduce
from operator import getitem


#
logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)

#
T = TypeVar('T')  # generic type for type hinting
P = ParamSpec('P')  # generic parameters spec for type hinting


def validate_variable_type(var, allowed_instance_types):
    if not isinstance(var, allowed_instance_types):
        raise Exception(
            f"Variable '{var}' must be an instance of one of allowed_instance_types={allowed_instance_types}. Type witnessed: {type(var)}"
        )


def get_hexdigest_of_persistent_md5_hash_of_tuple(t: tuple) -> str:
    m = hashlib.md5()
    for s in t:
        m.update(str(s).encode())
    return m.hexdigest()


def get_dataclass_as_dict(data_cls):
    return {field.name: getattr(data_cls, field.name) for field in fields(data_cls)}


def system_call(command_str, cwd=None, timeout_seconds=None, env_vars_dict=None):
    logger.debug(
        f"Running system call.\nCurrent working directory: {cwd}\n Command:\n{command_str}"
    )
    proc = subprocess.run(
        command_str,
        cwd=cwd,
        shell=True,
        text=True,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=timeout_seconds,
        env=env_vars_dict,
    )
    logger.debug(
        f"System call returned: {proc}\n\nstdout:{proc.stdout}\n\nstderr:{proc.stderr}\n"
    )

    return proc


class CleanExit(object):
    def __init__(self):
        pass

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, exc_tb):
        return False  # (let the exception propagate, so a failed run exits with an error)


def filter_kwargs_for_callable(d: dict, callable: Callable[P, T]) -> dict:
    spec = inspect.getfullargspec(callable)
    if spec.varkw is not None:  # (it takes **kwargs: everything is accepted)
        return dict(d)
    return {k: v for k, v in d.items() if k in spec.args or k in spec.kwonlyargs}


def get_nested_dict_item(dic: dict, nested_keys: Iterable[Hashable]) -> Any:
    """Get item in nested dictionary"""

    return reduce(getitem, nested_keys, dic)


def set_nested_dict_item(dic: dict, nested_keys: Iterable[Hashable], value: Any) -> dict:
    """Set item in nested dictionary"""

    reduce(getitem, nested_keys[:-1], dic)[nested_keys[-1]] = value
    return dic


def find_key_values_in_dict(nested_dict, key):
    result = []

    def traverse_dict(d):
        for k, v in d.items():
            if k == key:
                result.append(v)
            elif isinstance(v, dict):
                traverse_dict(v)

    traverse_dict(nested_dict)
    return result

def unpack_step_params(flat_dict, prefix, key_to_kwarg_suffix=None):
    plen = len(prefix) + 1  # to remove prefix and dot
    kwargs = {}

    for key, param in flat_dict.items():
        if key.startswith(prefix) and param.value is not None:
            stripped_key = key[plen:]
            kwarg_name = key_to_kwarg_suffix.get(key, f"{stripped_key}_parameter") if key_to_kwarg_suffix else f"{stripped_key}_parameter"
            kwargs[kwarg_name] = param

    return kwargs


def sort_list_by_another_list(list_to_be_sorted: list, list_to_sort_by: list) -> list:
    """Sort one list by the sort order of another list"""
    return tuple(zip(*sorted(zip(list_to_be_sorted, list_to_sort_by), key=lambda x: x[1])))[0]
