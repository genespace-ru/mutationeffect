package ru.biosoft.mutationeffect.data.gene;

import java.util.Collection;
import java.util.List;

public abstract class TranscriptsProvider
{
    public abstract List<Transcript> getTranscripts() throws Exception;
    
    protected boolean onlyProteinCoding;
    public boolean isOnlyProteinCoding()
    {
        return onlyProteinCoding;
    }
    public void setOnlyProteinCoding(boolean value)
    {
        this.onlyProteinCoding = value;
    }
    
    protected boolean loadCDS = true;
    public boolean isLoadCDS()
    {
        return loadCDS;
    }
    public void setLoadCDS(boolean value)
    {
        this.loadCDS = value;
    }
    
}
