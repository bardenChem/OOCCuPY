"""Operational logging compatibility for historical pDynamo callers."""
from functools import wraps
import logging
from pathlib import Path

from core.logging import LogManager, project_logger


class _ProjectLogger(logging.LoggerAdapter):
    """Close file handlers after each legacy message.

    New workflows can retain one LogManager context for the whole operation.
    """
    def __init__(self, name, directory, debug, level):
        self.directory = directory
        self.debug_file = debug
        self.console_level = level
        super().__init__(logging.getLogger(name), {})

    def isEnabledFor(self, level):
        scoped = project_logger(self.directory, backend="pDynamo", debug=self.debug_file)
        if scoped is not None:
            return scoped.isEnabledFor(level)
        return level >= (logging.DEBUG if self.debug_file else min(logging.INFO, self.console_level))

    def log(self, level, msg, *args, **kwargs):
        if not self.isEnabledFor(level):
            return
        if project_logger(self.directory, backend="pDynamo", debug=self.debug_file) is not None:
            logging.getLogger(f"pDynamoWrapper.{self.logger.name}").log(level, msg, *args, **kwargs)
        else:
            with LogManager(self.directory, debug=self.debug_file, console_level=self.console_level,
                            component=self.logger.name, backend="pDynamo",
                            project=str(self.directory)) as scoped:
                scoped.log(level, msg, *args, **kwargs)


class DebugLogger:
    """Legacy factory retained for callers using the old import."""

    @classmethod
    def get_logger(cls, name, output_dir=None, enable_debug_file=False, verbosity="INFO"):
        if output_dir is None:
            return logging.getLogger(name)
        level = getattr(logging, verbosity.upper(), logging.INFO)
        return _ProjectLogger(name, Path(output_dir).resolve(), enable_debug_file, level)


def get_logger(module_name, output_dir=None, enable_debug_file=False, verbosity="INFO"):
    return DebugLogger.get_logger(module_name, output_dir, enable_debug_file, verbosity)


class FunctionLogger:
    @staticmethod
    def log_function(func):
        logger = logging.getLogger(func.__module__)

        @wraps(func)
        def wrapper(*args, **kwargs):
            logger.debug("Entering %s", func.__qualname__)
            result = func(*args, **kwargs)
            logger.debug("Leaving %s", func.__qualname__)
            return result

        return wrapper


def log_step_start(logger, step_name, **context):
    """
    Log the start of a processing step with context information.
    
    Usage:
    ------
    log_step_start(logger, "NEB Initialization", 
                   spring_constant=500.0, 
                   bins=12)
    """
    context_str = " | ".join(f"{k}={v}" for k, v in context.items())
    if context_str:
        logger.info(f"{'='*70}")
        logger.info(f">>> STARTING: {step_name}")
        logger.info(f"    Context: {context_str}")
        logger.info(f"{'='*70}")
    else:
        logger.info(f">>> STARTING: {step_name}")


def log_step_end(logger, step_name, **results):
    """
    Log the end of a processing step with results.
    
    Usage:
    ------
    log_step_end(logger, "NEB Initialization", 
                 frames_created=12,
                 initial_rms=1.5)
    """
    results_str = " | ".join(f"{k}={v}" for k, v in results.items())
    if results_str:
        logger.info(f"{'='*70}")
        logger.info(f"<<< COMPLETED: {step_name}")
        logger.info(f"    Results: {results_str}")
        logger.info(f"{'='*70}")
    else:
        logger.info(f"<<< COMPLETED: {step_name}")


def log_checkpoint(logger, checkpoint_name, status="OK", message=""):
    """
    Log a checkpoint for debugging state at specific points.
    
    Usage:
    ------
    log_checkpoint(logger, "Trajectory Loading", status="OK", 
                   message="Loaded 25 frames from source")
    """
    status_symbol = "✓" if status == "OK" else "✗" if status == "ERROR" else "⚠"
    msg = f"[{status_symbol}] CHECKPOINT: {checkpoint_name}"
    if message:
        msg += f" - {message}"
    
    if status == "ERROR":
        logger.error(msg)
    elif status == "WARNING":
        logger.warning(msg)
    else:
        logger.info(msg)
