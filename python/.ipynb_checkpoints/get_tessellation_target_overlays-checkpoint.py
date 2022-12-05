import logging
import setup_analysis as sa
from tessellation_overlays import main, parse_arguments


if __name__ == "__main__":

    logging.basicConfig(
        filename = sa.fp_logging_py,
        level = logging.DEBUG
    )
    logger = logging.getLogger(__name__)

    # create console handler and set level to debug
    ch = logging.StreamHandler()
    ch.setLevel(logging.DEBUG)
    # create formatter
    formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
    # add formatter to ch
    ch.setFormatter(formatter)
    # add ch to logger
    logger.addHandler(ch)

    args = parse_arguments()

    main(args, logger, use = "write_files")
