select seq_region.name,seq_region.length from seq_region join coord_system using(coord_system_id) where coord_system.version='GRCh38' order by 2 desc;

