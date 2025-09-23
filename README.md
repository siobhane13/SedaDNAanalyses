# SedaDNAanalyses

First login to the cloud server using ssh

```ssh a1739987@p2-log-2.hpc.adelaide.edu.au```

  can login to p1 or p2

### Creating and managing folders

First need to navigate to home directory

```cd /hpcfs/users/a1739987/```

Once there can create new directory to store data and work from

```mkdir 250618_INO_SEvBLlJWo_MainSedimentAustralia```

```mkdire 250618_INO_SEvBLlJWo_PilotSedimentAustralia```

### Uploading data from Garvin

Have been given command to run, just copy and paste

```curl -L -o 250813_A01520_0316_BHJVYTDSXF-lane1.tar.gz 'https://filesender.aarnet.edu.au/download.php?token=2a57c378-d44e-446f-8e8d-1ccc3ea7536b&files_ids=26061739```

```curl -L -o 250813_A01520_0316_BHJVYTDSXF-lane1.tar.gz.md5 'https://filesender.aarnet.edu.au/download.php?token=771d5e8b-143f-4d9f-84b9-05934d20ae14&files_ids=26064382```

  (Repeat this for the remaining 3 lanes)
  Download both files and the run to check everything copied correctly
  
  ```md5sum 250813_A01520_0316_BHJVYTDSXF-lane1.tar.gz.md5```

### Upload to Mediaflux

Navigate to Mediaflux

```cd /uofaresstor/Adelaide-acad-data-0014/NGS/```

Create folder in NGS for raw data
To copy files to Mediaflux

```rsync -Pavr /hpcfs/users/a1739987/250618_INO_SEvBLlJWo_MainSedimentAustralia```

May need to change permissions

```chmod 755 250618_INO_SEvBLlJWo_MainSedimentAustralia``` (when in NGS/)

```chmod 744 *``` (when in 250618_INO_SEvBLlJWo_PilotSedimentAustralia or 250618_INO_SEvBLlJWo_MainSedimentAustralia)

  Octal digit permission
  	bits	    rwx	granted operations
  7	4 + 2 + 1	rwx	read, write and execute
  6	4 + 2	    rw-	read and write
  5	4     + 1	r-x	read and execute
  4	4	        r--	read only
  3	    2 + 1	-wx	write and execute
  2	    2	    -w-	write only
  1	        1	--x	execute only
  0		        ---	none

To see whether I have write permission to a file or folder

```test -w //uofaresstor/Adelaide-acad-data-0014/Siobhan/250813_A01520_0316_BHJVYTDSXF-lane4.tar.gz && echo "You have write access." || echo "You do not have write access."```

  can change the path to whatever file needed

## Working with the data

### Demultiplexing
Requires the .tar.gz files to be unzipped

```tar -zxvf 250813_A01520_0316_BHJVYTDSXF-lane1.tar.gz```

  This has to be done on each of the files that is zipped



