"""Stand-in for gear.serverconfig that reads the ini file named by GEAR_TEST_INI (none: empty config)."""

import configparser
import os


class ServerConfig:
    def parse(self):
        config = configparser.ConfigParser()
        if os.environ.get("GEAR_TEST_INI"):
            config.read(os.environ["GEAR_TEST_INI"])
        return config
